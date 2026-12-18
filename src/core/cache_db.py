"""Thread-safe persistent SQLite WAL cache for biomedical API lookups.

Eliminates scattered tiny JSON cache files, supports concurrent FastAPI/batch workers,
and enables instant repeat queries (<1 ms) across gnomAD, CIViC, Open Targets, cBioPortal,
MaveDB, PDBe mappings, and UniProt gene resolution.
"""

from __future__ import annotations

import atexit
import json
import sqlite3
import threading
import time
from pathlib import Path
from typing import Any

_LOCAL = threading.local()
_INIT_LOCK = threading.Lock()
_INITIALIZED_PATHS: set[str] = set()
_PATH_GEN: dict[str, int] = {}
_ALL_CONNS: list[tuple[str, sqlite3.Connection]] = []


def _get_conn(db_path: Path) -> sqlite3.Connection:
    key = str(db_path.resolve())
    cur_gen = _PATH_GEN.get(key, 0)
    conns: dict[str, tuple[int, sqlite3.Connection]] = getattr(_LOCAL, "conns", {})
    cached_entry = conns.get(key)
    if cached_entry is not None and cached_entry[0] == cur_gen and key in _INITIALIZED_PATHS:
        return cached_entry[1]

    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(key, timeout=30.0, check_same_thread=False)
    conn.execute("PRAGMA journal_mode=WAL;")
    conn.execute("PRAGMA synchronous=NORMAL;")

    with _INIT_LOCK:
        if key not in _INITIALIZED_PATHS:
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS api_cache (
                    namespace TEXT NOT NULL,
                    cache_key TEXT NOT NULL,
                    payload_json TEXT NOT NULL,
                    updated_at REAL NOT NULL,
                    PRIMARY KEY (namespace, cache_key)
                )
                """
            )
            conn.commit()
            _INITIALIZED_PATHS.add(key)
        cur_gen = _PATH_GEN.get(key, 0)
        _ALL_CONNS.append((key, conn))

    conns[key] = (cur_gen, conn)
    _LOCAL.conns = conns
    return conn


def close_cache_connections(db_path: Path | None = None) -> None:
    """Close open SQLite connections (optionally scoped to one db_path) for clean shutdown / tests."""
    target_key = str(db_path.resolve()) if db_path is not None else None
    with _INIT_LOCK:
        remaining: list[tuple[str, sqlite3.Connection]] = []
        closed_keys: set[str] = set()
        for k, conn in _ALL_CONNS:
            if target_key is None or k == target_key:
                try:
                    conn.close()
                except Exception:
                    pass
                _INITIALIZED_PATHS.discard(k)
                closed_keys.add(k)
            else:
                remaining.append((k, conn))
        if target_key is not None:
            closed_keys.add(target_key)
        for k in closed_keys:
            _PATH_GEN[k] = _PATH_GEN.get(k, 0) + 1
        _ALL_CONNS[:] = remaining
    conns: dict[str, tuple[int, sqlite3.Connection]] = getattr(_LOCAL, "conns", {})
    if target_key is None:
        conns.clear()
    else:
        conns.pop(target_key, None)


atexit.register(close_cache_connections)


def cache_get(db_path: Path, namespace: str, cache_key: str, max_age_seconds: int | None = None) -> Any | None:
    conn = _get_conn(db_path)
    row = conn.execute(
        "SELECT payload_json, updated_at FROM api_cache WHERE namespace = ? AND cache_key = ?",
        (namespace, cache_key),
    ).fetchone()
    if not row:
        return None
    payload_json, updated_at = row
    if max_age_seconds is not None and (time.time() - float(updated_at)) > max_age_seconds:
        return None
    try:
        return json.loads(payload_json)
    except json.JSONDecodeError:
        return None


def cache_set(db_path: Path, namespace: str, cache_key: str, payload: Any) -> None:
    conn = _get_conn(db_path)
    conn.execute(
        """
        INSERT INTO api_cache (namespace, cache_key, payload_json, updated_at)
        VALUES (?, ?, ?, ?)
        ON CONFLICT(namespace, cache_key) DO UPDATE SET
            payload_json = excluded.payload_json,
            updated_at = excluded.updated_at
        """,
        (namespace, cache_key, json.dumps(payload), time.time()),
    )
    conn.commit()
