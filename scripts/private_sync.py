"""Publish only to the owner's verified private GitHub repository. No force pushes."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
OWNER = "sarapalizdar4"
NAME = "open-system-perceptual-decision-making"
SLUG = f"{OWNER}/{NAME}"
REMOTE = f"https://github.com/{SLUG}.git"
API = f"repos/{SLUG}"


def run(*cmd):
    return subprocess.check_output(cmd, cwd=ROOT, text=True).strip()


def require(condition, reason):
    if not condition:
        raise SystemExit(reason)


def api(resource, *options):
    return json.loads(run("gh", "api", "--hostname", "github.com", resource, *options))


def check_account():
    user = api("user")
    require(user['login'] == OWNER and user['type'] == 'User', 'Unexpected signed-in account.')
    return user["id"]


def check_repo(repo, owner_id):
    require(repo.get('private') is True and repo.get('visibility') == 'private',
            'Private visibility could not be verified.')
    require(repo['full_name'] == SLUG and repo['owner']['id'] == owner_id
            and repo['owner']['login'] == OWNER and repo['clone_url'] == REMOTE,
            'Repository identity mismatch.')
    require(not repo.get('archived') and not repo.get('fork'), 'Unexpected fork or archived repo.')


def git(*args):
    return run('git', '-c', 'credential.helper=', '-c',
               'credential.https://github.com.helper=!gh auth git-credential',
               '-c', 'http.followRedirects=false', *args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--create', action='store_true', help='Create a new private repo and push only to an empty target.')
    mode.add_argument('--update', action='store_true', help='Fast-forward a previously verified private main branch.')
    mode.add_argument('--check', action='store_true', help='Check GitHub identity and private visibility only.')
    args = parser.parse_args()
    os.environ['GIT_TERMINAL_PROMPT'] = '0'
    uid = check_account()
    if args.check:
        check_repo(api(API),uid)
        print(f'{SLUG} is private and owned by the authenticated user.')
        return
    require(git('branch','--show-current') == 'main', 'Check out main first.')
    require(not git('status','--porcelain'), 'Only publish a clean, committed tree.')
    local = git('rev-parse','HEAD')
    subprocess.run(['make','check',f'PYTHON={sys.executable}'], cwd=ROOT, check=True)
    if args.create:
        require('origin' not in git('remote').splitlines(), 'A remote already exists.')
        # GitHub refuses a duplicate repository name. No fallback to a different owner or name.
        created = api('user/repos','--method','POST','-f','name='+NAME,'-F','private=true',
                      '-F','auto_init=false','-f','description=41-state model of perceptual decisions and pulse-order effects')
        check_repo(created,uid)
    info = api(API)
    check_repo(info,uid)
    if args.create:
        require(created['id'] == info['id'], 'Created repository ID changed.')
        git('remote','add','origin',REMOTE)
    require(git('remote','get-url','--all','origin') == REMOTE and
            git('remote','get-url','--push','--all','origin') == REMOTE,
            'Refusing unexpected remote URL or additional push destination.')
    refs = git('ls-remote','--heads','origin')
    if args.create:
        require(not refs, 'The newly created remote already has branches.')
    else:
        tips = [r.split()[0] for r in refs.splitlines() if r.endswith('\trefs/heads/main')]
        require(len(tips) == 1, 'Expected a main branch for an update.')
        git('merge-base','--is-ancestor',tips[0],local)
    require(check_account() == uid, 'Account changed during verification.')
    before = api(API)
    check_repo(before,uid)
    require(before['id'] == info['id'], 'Repository ID changed before push.')
    print('Verified private destination', before['html_url'], flush=True)
    git('push','--set-upstream','origin','main:refs/heads/main')
    after = api(API)
    check_repo(after,uid)
    require(after['id'] == info['id'], 'Repository ID changed after push.')
    require(api(API+'/git/ref/heads/main')['object']['sha'] == local, 'Unexpected remote main SHA.')
    print(after['html_url'],local,after['visibility'])


if __name__ == '__main__':
    main()
