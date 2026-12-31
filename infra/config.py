"""The ingest stack's settings. The bucket and tag are Ski Atlas's (its domain.config.ts): the ingest writes into
Ski Atlas's data bucket, in the same account, and its costs show under Ski Atlas's tag. No account id is kept
here: program.py reads it from the AWS profile at deploy time."""
REGION = 'us-east-1'
PROFILE = 'johnnyhonda'
# Ski Atlas's data bucket is this prefix followed by the account id
DATA_BUCKET_PREFIX = 'skieratlas-data-'
PREFIX = 'cache/_domain/models/'
NAME = 'skieratlas-ingest'
# the forecast record (ingest/record.py): its own function, so it never takes the ingest's one run at a time
RECORD_NAME = f'{NAME}-record'
RECORD_EVERY = 'rate(5 minutes)'   # NBM has a new run every hour, sometimes minutes apart: none is missed
RECORD_TIMEOUT_S = 600   # builds NBM's newest run from NOAA (about 90 s; a cold cache or new points about 130 s)
# the ensembles (ingest/ensembles.py): their own function on a schedule; a new run every 6 hours, complete in the
# agencies' buckets hours later, so every 15 minutes finds each soon after, and lets a first fetch of several
# GB go on over a few starts
ENS_NAME = f'{NAME}-ens'
ENS_EVERY = 'rate(15 minutes)'
TAG = {'app': 'skieratlas'}
# Pulumi Cloud: this repo's own project and stack (its token in the git-ignored .env, never printed)
PROJECT = 'skieratlas-ingest'
STACK = 'prod'
PULUMI_VERSION = '3.283.0'
# Who may deploy (infra/access.py, its own stack, run only on the owner's machine)
ACCESS_PROJECT = 'skieratlas-ingest-access'
GITHUB = 'johnnyhonda/ski-atlas-opendata'
# from `gh api repos/johnnyhonda/ski-atlas-opendata/actions/oidc/customization/sub` (immutable subject: owner
# and repository by numeric id, so a renamed or recreated repository with the same name isn't trusted)
SUBJECT_PREFIX = 'repo:johnnyhonda@35375773/ski-atlas-opendata@1514022180'
ENVIRONMENT = 'production'
BRANCH = 'main'
# outside NAME's resources, so a deploy can't change its own role
DEPLOY_ROLE = 'ski-atlas-opendata-github-deploy'
# Measured in Phase 0: the ensembles' decode is CPU-bound and peaked at 822 MB at 1024 MB; NBM takes a minute
MEMORY_MB = 1536
TIMEOUT_S = 900
