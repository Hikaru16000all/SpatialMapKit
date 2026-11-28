from pathlib import Path
import sys
import tomllib

repo_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(repo_root / "src"))
project_metadata = tomllib.loads((repo_root / "pyproject.toml").read_text(encoding="utf-8"))["project"]

project = "SpatialMapKit"
copyright = "2026, SpatialMapKit contributors"
author = "SpatialMapKit contributors"
release = project_metadata["version"]
extensions = ["myst_nb"]
source_suffix = {".md": "myst-nb", ".ipynb": "myst-nb"}
root_doc = "index"
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]
html_theme = "furo"
html_title = "SpatialMapKit"
html_theme_options = {
    "navigation_with_keys": True,
    "sidebar_hide_name": False,
}
nb_execution_mode = "off"
myst_enable_extensions = ["colon_fence", "deflist"]
