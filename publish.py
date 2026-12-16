"""Export the 28 aggregate rows for the offline explorer. No HTTP server needed."""
import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parent
with (root/'sweep.csv').open() as src:
    rows = [{k: v if k=='pulse' else float(v) if v else None for k,v in row.items()}
            for row in csv.DictReader(src)]
with (root/'explorer.js').open('w', newline='\n') as out:
    out.write('const experiments = ' + json.dumps(rows, indent=2) + ';\n')
