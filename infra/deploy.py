"""Deploy the ingest stack: python -I infra/deploy.py [preview|up|destroy]

Normally run by the Deploy workflow (.github/workflows/deploy.yml), which gets AWS credentials and a Pulumi
Cloud token from GitHub's OIDC token. From the owner's machine (emergencies) it uses the Pulumi Cloud token in
the git-ignored .env (PULUMI_ACCESS_TOKEN) and the AWS profile in config.py. Either way it uses a Pulumi CLI
pinned to the SDK, installed into .pulumi/ and isolated from any other Pulumi login.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from pulumi import automation as auto  # noqa: E402
from semver import VersionInfo  # noqa: E402

import config  # noqa: E402
from program import program  # noqa: E402

ROOT = HERE.parent


def env():
    ci = bool(os.environ.get('CI'))
    if not ci:
        dotenv = ROOT / '.env'
        for line in (dotenv.read_text().splitlines() if dotenv.exists() else []):
            k, _, v = line.partition('=')
            if k.strip() == 'PULUMI_ACCESS_TOKEN':
                os.environ['PULUMI_ACCESS_TOKEN'] = v.strip().strip('"\'')
        os.environ['AWS_PROFILE'] = config.PROFILE
    if not os.environ.get('PULUMI_ACCESS_TOKEN'):
        sys.exit('PULUMI_ACCESS_TOKEN missing: add it to .env at the repo root' if not ci
                 else 'PULUMI_ACCESS_TOKEN missing: the workflow\'s Pulumi OIDC step should set it')
    os.environ['AWS_REGION'] = config.REGION
    os.environ['PULUMI_SKIP_UPDATE_CHECK'] = 'true'


def workspace(project):
    home = ROOT / '.pulumi'
    cmd = auto.PulumiCommand.install(root=str(home / 'cli'), version=VersionInfo.parse(config.PULUMI_VERSION))
    return auto.LocalWorkspaceOptions(pulumi_home=str(home), pulumi_command=cmd,
                                      project_settings=auto.ProjectSettings(name=project, runtime='python'))


def main():
    action = sys.argv[1] if len(sys.argv) > 1 else 'preview'
    env()
    stack = auto.create_or_select_stack(stack_name=config.STACK, project_name=config.PROJECT, program=program,
                                        opts=workspace(config.PROJECT))
    stack.set_config('aws:region', auto.ConfigValue(config.REGION))
    for k, v in config.TAG.items():
        stack.set_config(f'aws:defaultTags.tags.{k}', auto.ConfigValue(v), path=True)
    out = {'on_output': print}
    if action == 'preview':
        stack.preview(**out)
    elif action == 'up':
        r = stack.up(**out)
        print({k: v.value for k, v in r.outputs.items()})
    elif action == 'destroy':
        stack.destroy(**out)
    else:
        sys.exit(f'unknown action {action}')


if __name__ == '__main__':
    main()
