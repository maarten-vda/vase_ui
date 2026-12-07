FROM python:3.10.11-slim

WORKDIR /app

RUN pip install --no-cache-dir \
    numpy==2.2.6 \
    pandas==2.2.3 \
    requests==2.32.3 \
    scipy==1.15.1 \
    openpyxl==3.1.5

COPY . .

ENTRYPOINT ["python", "/app/process_multisample_sheet.py"]
