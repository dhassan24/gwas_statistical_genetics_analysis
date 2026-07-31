import json

path = "analysis/gwas_statistical_genetics_analysis.ipynb"

with open(path, "r", encoding="utf-8") as f:
    nb = json.load(f)


def clean_widgets(obj):
    """
    Recursively remove widget-related keys.
    """
    if isinstance(obj, dict):
        keys_to_remove = [
            "widgets",
            "referenced_widgets",
            "application/vnd.jupyter.widget-view+json",
            "application/vnd.jupyter.widget-state+json",
        ]

        for key in keys_to_remove:
            obj.pop(key, None)

        for value in obj.values():
            clean_widgets(value)

    elif isinstance(obj, list):
        for item in obj:
            clean_widgets(item)


clean_widgets(nb)


with open(path, "w", encoding="utf-8") as f:
    json.dump(nb, f, indent=1, ensure_ascii=False)


print("Finished removing all widget references.")
