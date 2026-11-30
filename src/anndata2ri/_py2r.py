from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING
from warnings import warn

import numpy as np
from anndata import AnnData
from rpy2.robjects import baseenv, conversion, default_converter, pandas2ri
from rpy2.robjects.conversion import localconverter
from rpy2.robjects.vectors import ListVector
from scipy import sparse

from . import _conv_name
from ._conv import converter, mat_py2rpy
from ._rpy2_ext import importr


if TYPE_CHECKING:
    import pandas as pd
    from rpy2.rinterface import Sexp
    from rpy2.robjects.methods import RS4


class NotConvertedWarning(Warning):
    """A warning for elements that have not been converted."""


dict_converter = conversion.Converter('Converter handling dicts')
dict_converter.py2rpy.register(np.bool_, lambda x: conversion.py2rpy(bool(x)))
dict_converter.py2rpy.register(np.integer, lambda x: conversion.py2rpy(int(x)))
dict_converter.py2rpy.register(np.floating, lambda x: conversion.py2rpy(float(x)))
dict_converter.py2rpy.register(np.bytes_, lambda x: conversion.py2rpy(bytes(x)))
dict_converter.py2rpy.register(np.str_, lambda x: conversion.py2rpy(str(x)))


# TODO(flying-sheep): #111 set stacklevel
# https://github.com/theislab/anndata2ri/issues/111
STACK_LEVEL = 2


@dict_converter.py2rpy.register(Mapping)
def py2rpy_dict(obj: Mapping) -> ListVector:
    """Try converting everything. For nested dicts, this needs itself to be registered."""
    converter = conversion.get_conversion()
    converted = {}
    for k, v in obj.items():
        try:
            converted[str(k)] = converter.py2rpy(v)
        except NotImplementedError as e:
            warn(str(e), NotConvertedWarning, stacklevel=STACK_LEVEL)
    # This tries to convert everything again. This works because py2rpy(Sexp) is the identity function
    return ListVector(converted)


def check_no_dupes(idx: pd.Index, name: str) -> bool:
    dupes = idx.duplicated().any()
    if dupes:
        warn(f'Duplicated {name}: {idx[idx.duplicated(keep=False)].sort_values()}', stacklevel=STACK_LEVEL + 1)
    return not dupes


def pairs_py2rpy(mat: np.ndarray | sparse.sparray | sparse.spmatrix) -> RS4:
    """Convert a square matrix to the SelfHits SingleCellExperiment uses for col/rowPairs.

    We build it ourselves because older SingleCellExperiment (e.g. 1.28) uses ``which(m != 0, arr.ind = TRUE)``,
    which returns named indices for sparse matrices, which ``SelfHits`` rejects.
    """
    coo = sparse.coo_array(mat)

    def vec(a: np.ndarray) -> Sexp:
        """numpy2ri adds a `dim` attribute to 1D arrays."""
        return baseenv['as.vector'](mat_py2rpy(a))

    return importr('S4Vectors').SelfHits(
        vec((coo.row + 1).astype(np.int32)), vec((coo.col + 1).astype(np.int32)), nnode=coo.shape[0], x=vec(coo.data)
    )


@converter.py2rpy.register(AnnData)
def py2rpy_anndata(obj: AnnData) -> RS4:
    with localconverter(default_converter):
        s4v = importr('S4Vectors')
        sce = importr('SingleCellExperiment')
        x = {} if obj.X is None else dict(X=mat_py2rpy(obj.X.T))
        # obj.layers[None] aliases obj.X (AnnData ≥0.13), so skip it here.
        layers = {k: mat_py2rpy(v.T) for k, v in obj.layers.items() if k is not None}
        assays = ListVector({**x, **layers})

        row_args = {str(k): converter.py2rpy(v) for k, v in obj.var.items()}
        if check_no_dupes(obj.var_names, 'var_names'):
            row_args['row.names'] = pandas2ri.py2rpy(obj.var_names)
        row_data = s4v.DataFrame(**row_args)

        col_args = {str(k): converter.py2rpy(v) for k, v in obj.obs.items()}
        if check_no_dupes(obj.obs_names, 'obs_names'):
            col_args['row.names'] = pandas2ri.py2rpy(obj.obs_names)
        col_data = s4v.DataFrame(**col_args)

        # Convert everything we know
        with localconverter(converter + dict_converter):
            metadata = py2rpy_dict(obj.uns)

        rd_args = {_conv_name.scanpy2sce(k): mat_py2rpy(obj.obsm[k]) for k in obj.obsm}
        reduced_dims = s4v.SimpleList(**rd_args)
        col_pairs = s4v.SimpleList(**{k: pairs_py2rpy(v) for k, v in obj.obsp.items()})
        row_pairs = s4v.SimpleList(**{k: pairs_py2rpy(v) for k, v in obj.varp.items()})

        return sce.SingleCellExperiment(
            assays=assays,
            rowData=row_data,
            colData=col_data,
            metadata=metadata,
            reducedDims=reduced_dims,
            colPairs=col_pairs,
            rowPairs=row_pairs,
        )
