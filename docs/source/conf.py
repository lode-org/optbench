"""Settings of the manual. CITATION.cff and meerkat.toml give the rest."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "_ext"))

extensions = ["optbench_assets", "optbench_seo", "meerkat.sphinx_site"]

html_theme_options = {
    "accent_color": "bronze",
    "globaltoc_expand_depth": 0,
    "page_layout": "default",
}

html_logo = html_favicon = "_static/logo.svg"
html_css_files = ["optbench.css"]
html_js_files = ["bench.js"]
html_permalinks = False

meerkat_nav_links = [
    {
        "title": "Suites",
        "url": "index",
        "children": [
            {"title": "Minimization", "url": "generated/suites/minimization"},
            {"title": "Saddle search", "url": "generated/suites/saddle-search"},
            {
                "title": "Double-ended saddle search",
                "url": "generated/suites/double-ended-saddle-search",
            },
            {"title": "Global optimization", "url": "generated/suites/globalopt"},
            {"title": "Lowest eigenvector", "url": "generated/suites/lowest-eigenvector"},
            {"title": "Transition state optimization", "url": "generated/suites/tsopt"},
            {"title": "Machine learning optimization", "url": "generated/suites/mlopt"},
            {"title": "Nudged elastic band", "url": "generated/suites/neb"},
            {"title": "Harmonic transition state theory", "url": "generated/suites/hTST"},
            {"title": "Accelerated molecular dynamics", "url": "generated/suites/accelerated-md"},
        ],
    },
]
