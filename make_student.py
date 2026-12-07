import argparse
import jupytext

parser = argparse.ArgumentParser(
    description="Clear the contents of cells titled 'solution'."
)
parser.add_argument("input_file", help="Python or Jupytext notebook file to read")
parser.add_argument("output_file", help="Output Jupyter notebook filename")
args = parser.parse_args()

notebook = jupytext.read(args.input_file)

for cell in notebook.cells:
    if cell.get("metadata", {}).get("title") == "solution":
        cell["source"] = ""
        if cell.get("cell_type") == "code":
            cell["outputs"] = []
            cell["execution_count"] = None

jupytext.write(notebook, args.output_file)
