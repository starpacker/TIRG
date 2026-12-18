"""Load the exact frozen legacy.py, decoding the UTF-8 BOM on price.py.
The original load() stopped before any data because exec rejects a BOM.
"""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
src=(here/'legacy.py').read_text('utf-8-sig')
before="src=(old/'price.py').read_text()"
after="src=(old/'price.py').read_text('utf-8-sig')"
assert src.count(before)==1
exec(src.replace(before,after))
