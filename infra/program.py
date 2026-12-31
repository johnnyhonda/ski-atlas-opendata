"""The ingest's AWS resources (docs/plan-replace-open-meteo.md in Ski Atlas, Design 3a). Only this stack's own:
an ECR repository and its image, the Lambda, its role and log group, and two more Lambdas on the same image, each
with its log group and schedule: the forecast record and the ensembles. The role can read and write only the models/ part of Ski Atlas's data
bucket; Ski Atlas grants it nothing, and can start the ingest but not the other two."""
import json
from pathlib import Path

import pulumi
import pulumi_aws as aws
import pulumi_docker_build as docker_build

from config import (DATA_BUCKET_PREFIX, ENS_EVERY, ENS_NAME, MEMORY_MB, NAME, PREFIX, RECORD_EVERY, RECORD_NAME,
                    RECORD_TIMEOUT_S, REGION, TIMEOUT_S)

ROOT = Path(__file__).resolve().parent.parent


# glibc gives each thread its own malloc arena, and the NBM build's fetch threads (decoding whole 3.7M-value
# fields) held 1.5 GB of the 1536 MB: two arenas keep the memory reused
MALLOC = {'MALLOC_ARENA_MAX': '2'}

def program():
    # The bucket's name ends in the account id, read from the deploying credentials rather than kept in the repo
    DATA_BUCKET = f'{DATA_BUCKET_PREFIX}{aws.get_caller_identity().account_id}'
    repo = aws.ecr.Repository('ingest', name=NAME, image_tag_mutability='MUTABLE', force_delete=True)
    aws.ecr.LifecyclePolicy('ingest-images', repository=repo.name, policy=json.dumps({'rules': [{
        'rulePriority': 1, 'description': 'keep the last 3 images',
        'selection': {'tagStatus': 'any', 'countType': 'imageCountMoreThan', 'countNumber': 3},
        'action': {'type': 'expire'}}]}))
    auth = aws.ecr.get_authorization_token_output(registry_id=repo.registry_id)
    image = docker_build.Image(
        'ingest-image',
        context={'location': str(ROOT)},
        dockerfile={'location': str(ROOT / 'Dockerfile')},
        platforms=['linux/arm64'],
        push=False,  # the registry export below pushes
        tags=[repo.repository_url.apply(lambda u: f'{u}:latest')],
        registries=[{'address': repo.repository_url, 'username': auth.user_name, 'password': auth.password}],
        # pushed to the repository as a single-platform Docker manifest, which Lambda takes
        exports=[{'registry': {'oci_media_types': False}}],
    )
    logs = aws.cloudwatch.LogGroup('ingest-logs', name=f'/aws/lambda/{NAME}', retention_in_days=14)
    record_logs = aws.cloudwatch.LogGroup('record-logs', name=f'/aws/lambda/{RECORD_NAME}', retention_in_days=14)
    ens_logs = aws.cloudwatch.LogGroup('ens-logs', name=f'/aws/lambda/{ENS_NAME}', retention_in_days=14)
    role = aws.iam.Role('ingest-role', name=NAME, assume_role_policy=json.dumps({'Version': '2012-10-17', 'Statement': [
        {'Effect': 'Allow', 'Principal': {'Service': 'lambda.amazonaws.com'}, 'Action': 'sts:AssumeRole'}]}))
    aws.iam.RolePolicy('ingest-access', role=role.id, policy=pulumi.Output.all(logs.arn, record_logs.arn, ens_logs.arn).apply(lambda arns: json.dumps({
        'Version': '2012-10-17', 'Statement': [
            {'Effect': 'Allow', 'Action': ['logs:CreateLogStream', 'logs:PutLogEvents'], 'Resource': [f'{a}:*' for a in arns]},
            {'Effect': 'Allow', 'Action': ['s3:GetObject', 's3:PutObject'],
             'Resource': f'arn:aws:s3:::{DATA_BUCKET}/{PREFIX}*'},
            # a missing latest.json answers NoSuchKey rather than AccessDenied
            {'Effect': 'Allow', 'Action': 's3:ListBucket', 'Resource': f'arn:aws:s3:::{DATA_BUCKET}',
             'Condition': {'StringLike': {'s3:prefix': [f'{PREFIX}*']}}},
        ]})))
    fn = aws.lambda_.Function(
        'ingest', name=NAME, role=role.arn, package_type='Image',
        image_uri=pulumi.Output.concat(repo.repository_url, '@', image.digest),
        architectures=['arm64'], memory_size=MEMORY_MB, timeout=TIMEOUT_S,
        environment={'variables': {'DATA_BUCKET': DATA_BUCKET, **MALLOC}},
        # one run at a time: a second start waits in Lambda's queue instead of doing the same work twice
        reserved_concurrent_executions=1,
        opts=pulumi.ResourceOptions(depends_on=[logs]))
    # an async start that fails isn't retried: Ski Atlas starts it again when it next needs the run
    aws.lambda_.FunctionEventInvokeConfig('ingest-async', function_name=fn.name, maximum_retry_attempts=0,
                                          maximum_event_age_in_seconds=3600)
    # The forecast record (ingest/record.py): the same image and role, its own entry point, one run at a time,
    # every RECORD_EVERY. A run that fails isn't retried: the next one, minutes later, records what's missing.
    record_fn = aws.lambda_.Function(
        'record', name=RECORD_NAME, role=role.arn, package_type='Image',
        image_uri=pulumi.Output.concat(repo.repository_url, '@', image.digest),
        image_config={'commands': ['ingest.record.handler']},
        architectures=['arm64'], memory_size=MEMORY_MB, timeout=RECORD_TIMEOUT_S,
        environment={'variables': {'DATA_BUCKET': DATA_BUCKET, **MALLOC}},
        reserved_concurrent_executions=1,
        opts=pulumi.ResourceOptions(depends_on=[record_logs]))
    aws.lambda_.FunctionEventInvokeConfig('record-async', function_name=record_fn.name, maximum_retry_attempts=0,
                                          maximum_event_age_in_seconds=900)
    rule = aws.cloudwatch.EventRule('record-schedule', name=RECORD_NAME, schedule_expression=RECORD_EVERY,
                                    description='The forecast record: each new NBM run (ingest/record.py)')
    aws.lambda_.Permission('record-schedule-invoke', action='lambda:InvokeFunction', function=record_fn.name,
                           principal='events.amazonaws.com', source_arn=rule.arn)
    aws.cloudwatch.EventTarget('record-target', rule=rule.name, arn=record_fn.arn)
    # The ensembles (ingest/ensembles.py): the same image and role, one run at a time, every ENS_EVERY; a start
    # that runs short of time stops with its fetched runs stored, and the next goes on
    ens_fn = aws.lambda_.Function(
        'ens', name=ENS_NAME, role=role.arn, package_type='Image',
        image_uri=pulumi.Output.concat(repo.repository_url, '@', image.digest),
        image_config={'commands': ['ingest.ensembles.handler']},
        architectures=['arm64'], memory_size=MEMORY_MB, timeout=TIMEOUT_S,
        environment={'variables': {'DATA_BUCKET': DATA_BUCKET, **MALLOC}},
        reserved_concurrent_executions=1,
        opts=pulumi.ResourceOptions(depends_on=[ens_logs]))
    aws.lambda_.FunctionEventInvokeConfig('ens-async', function_name=ens_fn.name, maximum_retry_attempts=0,
                                          maximum_event_age_in_seconds=600)
    ens_rule = aws.cloudwatch.EventRule('ens-schedule', name=ENS_NAME, schedule_expression=ENS_EVERY,
                                        description='The ensembles: each new run (ingest/ensembles.py)')
    aws.lambda_.Permission('ens-schedule-invoke', action='lambda:InvokeFunction', function=ens_fn.name,
                           principal='events.amazonaws.com', source_arn=ens_rule.arn)
    aws.cloudwatch.EventTarget('ens-target', rule=ens_rule.name, arn=ens_fn.arn)
    pulumi.export('function', fn.name)
    pulumi.export('record', record_fn.name)
    pulumi.export('ensembles', ens_fn.name)
    pulumi.export('image', image.digest)
