# AWS's Lambda base image for Python 3.13 on arm64
FROM public.ecr.aws/lambda/python:3.13-arm64
COPY requirements.txt ${LAMBDA_TASK_ROOT}/
RUN pip install --no-cache-dir -r ${LAMBDA_TASK_ROOT}/requirements.txt
COPY trial/ ${LAMBDA_TASK_ROOT}/trial/
COPY trial/lambda/handler.py ${LAMBDA_TASK_ROOT}/
CMD ["handler.handler"]
