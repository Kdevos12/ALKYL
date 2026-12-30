import pytest


def pytest_collection_modifyitems(config, items):
    """Skip rdkit-marked tests when RDKit is not installed."""
    try:
        import rdkit  # noqa: F401
        return
    except ImportError:
        pass
    skip = pytest.mark.skip(reason="RDKit is not installed")
    for item in items:
        if "rdkit" in item.keywords:
            item.add_marker(skip)
