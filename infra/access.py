"""Who may deploy, as code: its own Pulumi stack, run only on the owner's machine, never by a deploy, so a deploy
can't widen its own access:  .venv/bin/python -I infra/access.py [preview|deploy]

The same arrangement as Ski Atlas's release (its core/infra/access.ts):
  - the IAM role a deploy assumes, trusted only for GitHub's OIDC token from this repository (by its numeric
    ids) in the production environment, and allowed to touch only the ingest stack's own resources
  - (Pulumi Cloud's trust of the same token, for a short-lived personal access token, is a rule on Ski Atlas's
    issuer: Pulumi Cloud keeps one per address)
  - the repository's rules: the production environment accepts runs from main only; main can't be
    force-pushed or deleted; Actions may run only GitHub's own actions and the two named here, pinned to a
    commit; workflows' token is read-only unless a workflow asks for more; a first-time outside contributor's
    run waits for approval
Only people with write access can run a workflow by hand, and the owner is the only one: everyone else works
from a fork, whose runs get no credentials. The role's ARN and the Pulumi organization are environment
secrets, not because they're credentials but so the public run logs show them masked.

Needs the AWS profile (config.PROFILE), PULUMI_ACCESS_TOKEN in .env, and a GitHub CLI login for the owner.
"""
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pulumi  # noqa: E402
import pulumi_aws as aws  # noqa: E402
import pulumi_github as github  # noqa: E402
from pulumi import automation as auto  # noqa: E402

import config  # noqa: E402
from deploy import env, workspace  # noqa: E402

GITHUB_OIDC = 'token.actions.githubusercontent.com'
ADMIN_ROLE = 5   # a repository's admin role, for rulesets' bypass list (the owner)
ALLOWED_ACTIONS = ['aws-actions/configure-aws-credentials@*', 'pulumi/auth-actions@*']


def access_program(pulumi_login, github_token):
    def program():
        owner, repository = config.GITHUB.split('/')
        subject = f'{config.SUBJECT_PREFIX}:environment:{config.ENVIRONMENT}'
        acct = aws.get_caller_identity().account_id
        region = config.REGION
        tags = dict(config.TAG)

        # GitHub's OIDC provider is the account's (Ski Atlas and other sites use it too): looked up, not managed
        provider = aws.iam.get_open_id_connect_provider(url=f'https://{GITHUB_OIDC}')
        role = aws.iam.Role('deploy-role', name=config.DEPLOY_ROLE,
                            description=f'Deploys of {config.GITHUB}: GitHub Actions, {config.ENVIRONMENT} environment only',
                            max_session_duration=3600, tags=tags,
                            assume_role_policy=json.dumps({'Version': '2012-10-17', 'Statement': [{
                                'Effect': 'Allow', 'Principal': {'Federated': provider.arn},
                                'Action': 'sts:AssumeRoleWithWebIdentity',
                                'Condition': {'StringEquals': {f'{GITHUB_OIDC}:aud': 'sts.amazonaws.com',
                                                               f'{GITHUB_OIDC}:sub': subject}}}]}))
        # What a deploy may touch: the ingest stack's own resources, by name (config.NAME: its image repository,
        # function, role and log group; the record's function, log group and schedule, named {NAME}-*, which
        # Ski Atlas's own names, skieratlas-api and the rest, don't match), and nothing else in the account. Reading is allowed broadly (Pulumi
        # reads what it manages). The role's own name is outside config.NAME, so a deploy can't change it.
        # A new kind of resource in program.py needs its actions added here, then `access.py deploy`.
        name = config.NAME
        aws.iam.RolePolicy('deploy-access', role=role.name, policy=json.dumps({'Version': '2012-10-17', 'Statement': [
            {'Sid': 'Read', 'Effect': 'Allow', 'Resource': '*', 'Action': [
                'ecr:GetAuthorizationToken', 'ecr:DescribeRepositories', 'lambda:List*', 'lambda:GetAccountSettings',
                'logs:Describe*', 'iam:Get*', 'iam:List*', 'events:Describe*', 'events:List*']},
            {'Sid': 'Images', 'Effect': 'Allow', 'Action': 'ecr:*',
             'Resource': f'arn:aws:ecr:{region}:{acct}:repository/{name}'},
            {'Sid': 'Function', 'Effect': 'Allow', 'Action': 'lambda:*',
             'Resource': [f'arn:aws:lambda:{region}:{acct}:function:{n}{s}' for n in (name, f'{name}-*') for s in ('', ':*')]},
            {'Sid': 'Logs', 'Effect': 'Allow', 'Action': 'logs:*',
             'Resource': [f'arn:aws:logs:{region}:{acct}:log-group:/aws/lambda/{n}{s}' for n in (name, f'{name}-*') for s in ('', ':*')]},
            {'Sid': 'Schedule', 'Effect': 'Allow', 'Action': 'events:*',
             'Resource': f'arn:aws:events:{region}:{acct}:rule/{name}-*'},
            {'Sid': 'OwnRole', 'Effect': 'Allow', 'Resource': f'arn:aws:iam::{acct}:role/{name}', 'Action': [
                'iam:CreateRole', 'iam:DeleteRole', 'iam:UpdateRole', 'iam:UpdateAssumeRolePolicy', 'iam:TagRole',
                'iam:UntagRole', 'iam:PutRolePolicy', 'iam:DeleteRolePolicy', 'iam:PassRole']},
        ]}))

        # Pulumi Cloud: the same token, from the same place, buys a personal access token for the stack's owner.
        # Pulumi Cloud keeps one issuer per address and Ski Atlas's access stack owns GitHub's, so the trust is a
        # rule there (its domain.config.ts release.pulumiAlsoTrusts), not a resource here.

        # The repository's rules
        gh = github.Provider('github', owner=owner, token=pulumi.Output.secret(github_token))
        opts = pulumi.ResourceOptions(provider=gh)
        envr = github.RepositoryEnvironment('deploy-environment', repository=repository, environment=config.ENVIRONMENT,
                                            can_admins_bypass=False,
                                            deployment_branch_policy={'custom_branch_policies': True, 'protected_branches': False},
                                            opts=opts)
        github.RepositoryEnvironmentDeploymentPolicy('deploy-environment-branch', repository=repository,
                                                     environment=envr.environment, branch_pattern=config.BRANCH, opts=opts)
        github.ActionsEnvironmentSecret('deploy-role-arn', repository=repository, environment=envr.environment,
                                        secret_name='AWS_ROLE_ARN', value=role.arn, opts=opts)
        github.ActionsEnvironmentSecret('deploy-pulumi-org', repository=repository, environment=envr.environment,
                                        secret_name='PULUMI_ORG', value=pulumi.Output.secret(pulumi_login), opts=opts)
        github.RepositoryRuleset('main-ruleset', repository=repository, name='main', target='branch', enforcement='active',
                                 conditions={'ref_name': {'includes': ['~DEFAULT_BRANCH'], 'excludes': []}},
                                 rules={'deletion': True, 'non_fast_forward': True},
                                 bypass_actors=[{'actor_type': 'RepositoryRole', 'actor_id': ADMIN_ROLE, 'bypass_mode': 'always'}],
                                 opts=opts)
        github.ActionsRepositoryPermissions('actions-permissions', repository=repository, enabled=True,
                                            allowed_actions='selected', sha_pinning_required=True,
                                            allowed_actions_config={'github_owned_allowed': True, 'verified_allowed': False,
                                                                    'patterns_alloweds': ALLOWED_ACTIONS},
                                            opts=opts)
        github.WorkflowRepositoryPermissions('workflow-permissions', repository=repository,
                                             default_workflow_permissions='read', can_approve_pull_request_reviews=False,
                                             opts=opts)
        pulumi.export('role', role.name)
    return program


def pulumi_user():
    """The Pulumi Cloud user the .env token belongs to: a personal account's organization is the user"""
    req = urllib.request.Request('https://api.pulumi.com/api/user', headers={
        'Authorization': f'token {os.environ["PULUMI_ACCESS_TOKEN"]}', 'Accept': 'application/vnd.pulumi+8'})
    with urllib.request.urlopen(req) as r:
        return json.load(r)['githubLogin']


def github_token(owner):
    """The GitHub CLI's token for the repository's owner (gh auth login), never printed"""
    try:
        return subprocess.run(['gh', 'auth', 'token', '--user', owner], check=True, capture_output=True,
                              text=True).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        sys.exit(f'no GitHub CLI login for {owner}: gh auth login')


def main():
    if os.environ.get('CI'):
        sys.exit('access.py runs only on the owner\'s machine')
    action = sys.argv[1] if len(sys.argv) > 1 else 'preview'
    if action not in ('preview', 'deploy'):
        sys.exit('usage: access.py [preview|deploy]')
    env()
    owner = config.GITHUB.split('/')[0]
    token = github_token(owner)
    stack = auto.create_or_select_stack(stack_name=config.STACK, project_name=config.ACCESS_PROJECT,
                                        program=access_program(pulumi_user(), token),
                                        opts=workspace(config.ACCESS_PROJECT))
    stack.set_config('aws:region', auto.ConfigValue(config.REGION))
    if action == 'preview':
        stack.preview(on_output=print, diff=True)
        return
    r = stack.up(on_output=print)
    # Not in the GitHub provider: runs from a first-time outside contributor's pull request wait for approval
    subprocess.run(['gh', 'api', '-X', 'PUT', f'repos/{config.GITHUB}/actions/permissions/fork-pr-contributor-approval',
                    '-f', 'approval_policy=all_external_contributors'], check=True, stdout=subprocess.DEVNULL,
                   env={**os.environ, 'GH_TOKEN': token})
    print('deploy role:', r.outputs['role'].value)


if __name__ == '__main__':
    main()
