"""Read labels and paths from resources/project.cfg for the Python scripts.

The shell steps read project.cfg with `source`. The plotting scripts read the
same file here, so that a new histone mark, condition label, or motif
collection set in project.cfg is used by the figures as well.

Only simple KEY=value lines are read; ${VAR} references to earlier keys are
expanded. Two optional display names can be added to project.cfg:
TREAT_NAME and CTRL_NAME (for example CTRL_NAME="Vehicle"). Without them,
the condition labels are used, except that "veh" is shown as "Vehicle".
"""

import re
from pathlib import Path

CONFIG_FILE = Path("resources/project.cfg")

DEFAULTS = {
    "RESOURCES": "resources",
    "RESULTS": "results",
    "ANTIBODY": "H3K27ac",
    "TREAT_LABEL": "DHT",
    "CTRL_LABEL": "veh",
    "JASPAR_MEME": "resources/JASPAR2022_CORE_vertebrates_non-redundant_pfms_meme.txt",
}

_LINE = re.compile(r"^\s*(?:export\s+)?([A-Za-z_][A-Za-z0-9_]*)=(.*)$")
_REFERENCE = re.compile(r"\$\{?([A-Za-z_][A-Za-z0-9_]*)\}?")


def _clean(value):
    value = value.strip()
    if value[:1] in {'"', "'"}:
        quote = value[0]
        end = value.find(quote, 1)
        return value[1:end] if end > 0 else value[1:]
    return value.split("#", 1)[0].strip()


def load(path=CONFIG_FILE):
    """Return the project settings as a dictionary of strings."""
    values = dict(DEFAULTS)
    path = Path(path)
    if path.exists():
        for line in path.read_text().splitlines():
            match = _LINE.match(line)
            if not match:
                continue
            key, raw = match.groups()
            value = _clean(raw)
            values[key] = _REFERENCE.sub(
                lambda ref: values.get(ref.group(1), ref.group(0)), value
            )
    values.setdefault("TREAT_NAME", values["TREAT_LABEL"])
    values.setdefault(
        "CTRL_NAME",
        "Vehicle" if values["CTRL_LABEL"] == "veh" else values["CTRL_LABEL"],
    )
    return values
