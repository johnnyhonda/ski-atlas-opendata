"""Deploy the ingest stack from the owner's machine: .venv/bin/python -I infra/deploy.py [preview|up|destroy]

Uses a Pulumi CLI pinned to the SDK, installed into .pulumi/ and isolated from any other Pulumi login, the
Pulumi Cloud token from the git-ignored .env (PULUMI_ACCESS_TOKEN) and the AWS profile in config.py.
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
    for line in (ROOT / '.env').read_text().splitlines():
        k, _, v = line.partition('=')
        if k.strip() == 'PULUMI_ACCESS_TOKEN':
            os.environ['PULUMI_ACCESS_TOKEN'] = v.strip().strip('"\'')
    if not os.environ.get('PULUMI_ACCESS_TOKEN'):
        sys.exit('PULUMI_ACCESS_TOKEN missing: add it to .env at the repo root')
    os.environ['AWS_PROFILE'] = config.PROFILE
    os.environ['AWS_REGION'] = config.REGION
    os.environ['PULUMI_SKIP_UPDATE_CHECK'] = 'true'


def main():
    action = sys.argv[1] if len(sys.argv) > 1 else 'preview'
    env()
    home = ROOT / '.pulumi'
    cmd = auto.PulumiCommand.install(root=str(home / 'cli'), version=VersionInfo.parse(config.PULUMI_VERSION))
    ws = auto.LocalWorkspaceOptions(pulumi_home=str(home), pulumi_command=cmd,
                                    project_settings=auto.ProjectSettings(name=config.PROJECT, runtime='python'))
    stack = auto.create_or_select_stack(stack_name=config.STACK, project_name=config.PROJECT, program=program, opts=ws)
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
