"""Public name for BGCV.

The scientific implementation stays importable as ``genecontext`` for saved
data and internal APIs. The public launcher is ``bgcv``.
"""
from genecontext import APP_ABBREVIATION, APP_NAME, DISTRIBUTION_NAME, __version__

__all__ = ['APP_ABBREVIATION', 'APP_NAME', 'DISTRIBUTION_NAME', '__version__']
