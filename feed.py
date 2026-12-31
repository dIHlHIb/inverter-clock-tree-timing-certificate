"""Check the file and the ordered device values. Return stdin bytes in memory."""
from vendor.law import card
from pathlib import Path
from hashlib import sha256
import re

def device_input(filename):
    path = Path(filename)
    if sha256(path.read_bytes()).hexdigest() != 'c9ed2e513523c57a76912a35b2860cb85e4aaa3402b69757d84efa9cc2fb8410':
        raise ValueError('unexpected device file')
    rows = []
    for name, line in zip(card.FIELDS, card.parameters(path).splitlines(), strict=True):
        a,b = re.fullmatch(r'B '+name+r'=dec\(nmos\?([^:]+):([^)]+)\);',line).groups()
        rows.append(f'{a} {b}\n')
    return ''.join(rows).encode('ascii')
