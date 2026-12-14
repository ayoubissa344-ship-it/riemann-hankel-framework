FROM python:3.12-slim
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY . .
ENV PYTHONPATH=/app/src MPLBACKEND=Agg
CMD ["sh", "-c", "python tests/run_tests.py && python scripts/verify_results.py"]
