"""Offline publication checks. No GitHub or Git process runs during these tests."""
from unittest import TestCase
from unittest.mock import patch
from scripts import private_sync as sync


class PrivateSyncTests(TestCase):
    def setUp(self):
        self.repo = dict(private=True, visibility='private', full_name=sync.SLUG,
                         owner={'login':sync.OWNER,'id':42}, clone_url=sync.REMOTE,
                         id=300, html_url=sync.REMOTE[:-4], fork=False, archived=False)

    def test_require_verified_visibility_and_owner(self):
        sync.check_repo(self.repo,42)
        for option in ({'visibility':'public'}, {'visibility':'internal'}, {'private':False},
                       {'owner':{'login':sync.OWNER,'id':43}}, {'fork':True},
                       {'archived':True}, {'clone_url':'https://example.invalid/repo.git'}):
            with self.subTest(option=option), self.assertRaises(SystemExit):
                sync.check_repo({**self.repo, **option},42)

    def test_wrong_account(self):
        with patch.object(sync,'api',return_value={'login':'other','type':'User','id':43}), self.assertRaises(SystemExit):
            sync.check_account()

    def flow(self, change_visibility=False, existing=False, sha='f'*40):
        calls = []
        self.calls = calls
        def gh(resource,*args):
            calls.append(('api',resource))
            if resource=='user':
                return {'login':sync.OWNER,'type':'User','id':42}
            if resource=='user/repos':
                self.assertIn('private=true',args)
                self.assertIn('auto_init=false',args)
                return self.repo
            if resource==sync.API:
                if change_visibility and calls.count(('api',sync.API)) == 2:
                    return {**self.repo,'visibility':'public','private':False}
                return self.repo
            if resource==sync.API+'/git/ref/heads/main':
                return {'object':{'sha':sha}}
            raise AssertionError(resource)
        def local(*args):
            calls.append(('git',args[0]))
            if args[0]=='branch': return 'main'
            if args[0]=='rev-parse': return 'f'*40
            if args[:2]==('remote','get-url'): return sync.REMOTE
            if existing and args[0]=='ls-remote': return '0'*40+'\trefs/heads/main'
            if args[0]=='push':
                self.assertEqual(args,('push','--set-upstream','origin','main:refs/heads/main'))
                self.assertEqual(calls[-2],('api',sync.API))
            return ''
        with patch.object(sync,'api',side_effect=gh), patch.object(sync,'git',side_effect=local), \
             patch.object(sync.subprocess,'run'), patch.object(sync.sys,'argv',['private_sync.py','--create']), \
             patch('builtins.print'), patch.dict(sync.os.environ,{}):
            sync.main()

    def test_push_is_blocked_if_visibility_changes_or_branches_exist(self):
        for case in ({'change_visibility':True},{'existing':True}):
            with self.assertRaises(SystemExit):
                self.flow(**case)
            self.assertNotIn(('git','push'),self.calls)

    def test_verify_remote_main_after_push(self):
        self.flow()
        self.assertIn(('git','push'), self.calls)
        self.assertEqual(self.calls[-1],('api',sync.API+'/git/ref/heads/main'))
        with self.assertRaises(SystemExit):
            self.flow(sha='e'*40)
