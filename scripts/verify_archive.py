"""Verify every original file byte for byte and check tracked content for obvious hazards."""
from pathlib import Path
import hashlib
import re
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / 'docs' / 'snapshot.sha256'


def verify():
    hashes = {}
    for line in SNAPSHOT.read_text().splitlines():
        sha, name = line.split('  ', 1)
        if name in hashes or not name.startswith('analyses/') or '..' in Path(name).parts:
            raise ValueError(f'Bad manifest entry: {name}')
        hashes[name] = sha
    if len(hashes) != 169:
        raise ValueError('Expected 168 original analysis files and the interactive explorer')
    actual = {p.relative_to(ROOT).as_posix() for p in (ROOT / 'analyses').rglob('*') if p.is_file()}
    if set(hashes) != actual:
        raise ValueError(f'Snapshot file list changed: {sorted(set(hashes) ^ actual)}')
    for name, sha in hashes.items():
        path = ROOT / name
        if path.is_symlink() or hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f'Snapshot mismatch: {name}')
    with zipfile.ZipFile(ROOT / 'analyses/recovery/bank.npz') as z:
        if sorted(z.namelist()) != ['p.npy','x.npy'] or z.testzip():
            raise ValueError('Unexpected recovery bank contents')
    print(f'{len(hashes)} verified analysis files match the source snapshot.')


def guard():
    # Pattern checks supplement manual review. Never print the matching contents.
    sensitive = re.compile(rb'-----BEGIN (?:[A-Z0-9 ]+ )?PRIVATE KEY-----|'
        rb'gh[pousr]_[a-zA-Z0-9]{30,}|github_pat_[a-zA-Z0-9_]{40,}|'
        rb'AKIA[A-Z0-9]{16}|sk-(?:proj-)?[a-zA-Z0-9_-]{32,}|'
        rb'https?://[^/\s:]{1,60}:[^/\s@]{3,}@')
    excluded = re.compile(r'(^|/)(\.env($|\.)|private/|raw/|participant[s_]|'
                          r'manuscripts?/|credentials|secrets/|id_rsa|id_ed25519)|'
                          r'\.(?:mat|pem|p12|key|edf|fif|docx?|tex|zip|bundle|so|pyc)$',re.I)
    if (ROOT / '.git').exists():
        data = subprocess.check_output(['git','ls-files','-z'],cwd=ROOT)
        paths = [ROOT / s.decode() for s in data.split(b'\0') if s]
    else:
        paths = [p for p in ROOT.rglob('*') if p.is_file()]
    for path in paths:
        name = path.relative_to(ROOT).as_posix()
        if path.is_symlink() or excluded.search(name) or path.stat().st_size >= 100*1024**2:
            raise ValueError(f'Review disallowed path or size: {name}')
        if sensitive.search(path.read_bytes()):
            raise ValueError(f'Review potential credential in {name}')
    print(f'Path, size and credential-pattern checks passed for {len(paths)} files.')


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Python assertions must be enabled.')
    verify()
    guard()
