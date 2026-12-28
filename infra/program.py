"""The ingest's AWS resources (docs/plan-replace-open-meteo.md in Ski Atlas, Design 3a). Only this stack's own:
an ECR repository and its image, the Lambda, its role and log group. The role can read and write only the
models/ part of Ski Atlas's data bucket; Ski Atlas grants it nothing."""
import json
from pathlib import Path

import pulumi
import pulumi_aws as aws
import pulumi_docker_build as docker_build

from config import DATA_BUCKET_PREFIX, MEMORY_MB, NAME, PREFIX, REGION, TIMEOUT_S

ROOT = Path(__file__).resolve().parent.parent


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
    role = aws.iam.Role('ingest-role', name=NAME, assume_role_policy=json.dumps({'Version': '2012-10-17', 'Statement': [
        {'Effect': 'Allow', 'Principal': {'Service': 'lambda.amazonaws.com'}, 'Action': 'sts:AssumeRole'}]}))
    aws.iam.RolePolicy('ingest-access', role=role.id, policy=logs.arn.apply(lambda logs_arn: json.dumps({
        'Version': '2012-10-17', 'Statement': [
            {'Effect': 'Allow', 'Action': ['logs:CreateLogStream', 'logs:PutLogEvents'], 'Resource': f'{logs_arn}:*'},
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
        environment={'variables': {'DATA_BUCKET': DATA_BUCKET}},
        # one run at a time: a second start waits in Lambda's queue instead of doing the same work twice
        reserved_concurrent_executions=1,
        opts=pulumi.ResourceOptions(depends_on=[logs]))
    # an async start that fails isn't retried: Ski Atlas starts it again when it next needs the run
    aws.lambda_.FunctionEventInvokeConfig('ingest-async', function_name=fn.name, maximum_retry_attempts=0,
                                          maximum_event_age_in_seconds=3600)
    pulumi.export('function', fn.name)
    pulumi.export('image', image.digest)
