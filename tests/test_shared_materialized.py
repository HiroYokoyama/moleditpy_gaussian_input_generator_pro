"""The shared periodic modules must be present before anything else runs.

They are not committed here -- ``scripts/materialize_shared.py`` copies them
out of the ``_periodic_shared`` submodule. A clone that skipped
``git submodule update --init`` or the materialize step gets a clear failure
here instead of a confusing import error deeper in the suite.
"""

import os

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PACKAGE_DIR = os.path.join(ROOT, "gaussian_input_generator_pro")

_REQUIRED = ("cell_model.py", "elements.py", "cell_preview.py", "structure_panel.py")

# A checkout that never initialized the submodule (CI without a submodule
# step) has nothing to compare against; once the workflow checks the
# submodule out, these tests assert the full materialization contract.
_SUBMODULE_VERSION = os.path.join(ROOT, "_periodic_shared", "VERSION")
if not os.path.isfile(_SUBMODULE_VERSION):
    pytest.skip("periodic submodule not initialized", allow_module_level=True)


@pytest.mark.parametrize("filename", _REQUIRED)
def test_the_shared_module_is_materialized(filename):
    path = os.path.join(PACKAGE_DIR, filename)
    assert os.path.isfile(path), (
        f"{filename} is missing. Run `git submodule update --init` then "
        "`python scripts/materialize_shared.py`."
    )


@pytest.mark.parametrize("filename", _REQUIRED)
def test_materialized_source_matches_pinned_release(filename):
    from pathlib import Path
    import re

    root = Path(ROOT)
    version = (root / "_periodic_shared" / "VERSION").read_text(encoding="utf-8").strip()
    source = root / "_periodic_shared" / "periodic_shared" / filename
    destination = Path(PACKAGE_DIR) / filename
    canonical = source.read_text(encoding="utf-8")
    assert destination.read_text(encoding="utf-8") == canonical
    match = re.search(r'^SHARED_MODULE_VERSION = "([^"]+)"', canonical, re.MULTILINE)
    assert match is not None and match.group(1) == version == "1.2.0"
