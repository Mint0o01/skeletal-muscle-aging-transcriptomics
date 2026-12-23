"""Execute this project's plain-Python cells and capture PNG and stdout outputs.

Run only on trusted local project code. No kernel magic or rich HTML required.
"""
import base64
import contextlib
import io
import json
import os
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
os.chdir(root)
sys.path.insert(0, str(root))
path = root / "aging_analysis.ipynb"
book = json.loads(path.read_text())
stream = io.StringIO()


def flush():
    content = stream.getvalue()
    if content:
        outputs.append({"output_type":"stream","name":"stdout","text":content.splitlines(True)})
    stream.seek(0)
    stream.truncate(0)


def capture_png(file):
    flush()
    encoded = base64.b64encode(file.read_bytes()).decode()
    outputs.append({"output_type":"display_data","data":{"image/png":encoded},
                    "metadata":{"image/png":{"width":850}}})


namespace = {"__name__":"__main__", "capture_png":capture_png}
number = 0
for cell in book["cells"]:
    if cell["cell_type"] != "code":
        continue
    number += 1
    outputs = []
    with contextlib.redirect_stdout(stream):
        exec(compile("".join(cell["source"]),cell["id"],"exec"),namespace)
    flush()
    cell.update(outputs=outputs,execution_count=number)
    print(f'Cell {number} completed')
path.write_text(json.dumps(book,indent=1,ensure_ascii=False)+"\n")
