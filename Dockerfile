# The ingest Lambda (infra/__main__.py): AWS's Lambda base image for Python 3.13 on arm64
FROM public.ecr.aws/lambda/python:3.13-arm64
COPY requirements.txt ${LAMBDA_TASK_ROOT}/
RUN pip install --no-cache-dir -r ${LAMBDA_TASK_ROOT}/requirements.txt
COPY ingest/ ${LAMBDA_TASK_ROOT}/ingest/
CMD ["ingest.handler.handler"]
