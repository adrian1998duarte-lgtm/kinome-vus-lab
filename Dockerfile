FROM python:3.12-slim

WORKDIR /app

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PORT=8780

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY app.py run_pipeline.py LICENSE CITATION.cff README.md PAPER_DRAFT_PREPRINT.md ./
COPY src ./src
COPY web ./web
COPY figures ./figures
COPY manuscript ./manuscript
COPY scripts ./scripts
COPY data/processed ./data/processed
COPY tests ./tests

RUN mkdir -p data/raw data/cache

EXPOSE 8780

CMD ["sh", "-c", "uvicorn app:app --host 0.0.0.0 --port ${PORT:-8780}"]
