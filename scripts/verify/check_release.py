"""Check all versioned release files for unintended data and secrets."""
import re,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
paths=subprocess.check_output(['git','ls-files','-z'],cwd=ROOT).decode().split('\0')[:-1]
assert paths
for name in paths:
    p=ROOT/name
    assert p.is_file() and not p.is_symlink(),name
    assert not any(k in name.lower() for k in ('__pycache__','.pyc','inputs/','build/','.venv','private/','temporary/','checkpoint/')),name
    data=p.read_bytes()
    assert len(data)<50_000_000,name
    patterns=[rb'/home/[^ /]+/',rb'/data/scratch/',rb'BEGIN (?:RSA |OPENSSH |EC |DSA )?PRIVATE KEY',rb'gh[pousr]_[A-Za-z0-9]{30,}',rb'github_pat_[A-Za-z0-9_]{40,}',rb'AKIA[0-9A-Z]{16}',rb'(?i:api[_-]?key|access[_-]?token)\s*[:=]\s*[\x22\x27][A-Za-z0-9_\-]{20,}']
    for q in patterns:
        if p.resolve()==Path(__file__).resolve():continue
        assert not re.search(q,data),f'Prohibited content in {name}'
print(f'Release scan passed: {len(paths)} staged files; no symlinks, input archives, machine paths or detected credential patterns.')
