import nbformat

path = "analysis/gwas_statistical_genetics_analysis.ipynb"

with open(path, "r", encoding="utf-8") as f:
    nb = nbformat.read(f, as_version=4)

print("Metadata before:", nb.metadata.keys())

if "widgets" in nb.metadata:
    del nb.metadata["widgets"]
    print("Removed widgets metadata")
else:
    print("No widgets metadata found")

with open(path, "w", encoding="utf-8") as f:
    nbformat.write(nb, f)

print("Notebook cleaned!")
