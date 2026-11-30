from __future__ import annotations

from typing import TYPE_CHECKING
from warnings import catch_warnings, filterwarnings, simplefilter

import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from anndata import AnnData
from pandas import DataFrame
from rpy2.robjects import baseenv, globalenv
from rpy2.robjects.conversion import localconverter
from scanpy.datasets import pbmc68k_reduced
from scipy import sparse

import anndata2ri
from anndata2ri._py2r import NotConvertedWarning
from anndata2ri._rpy2_ext import importr


if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path

    from rpy2.rinterface import Sexp

    from anndata2ri.test_utils import Py2R


def mk_ad_simple() -> AnnData:
    return AnnData(
        np.array([[1, 2, 3], [0.3, 0.2, 0.1]]),
        {'cluster': [1, 2], 0: [3, 4]},  # non-string column name: #62
        obsm=dict(X_pca=np.array([[1, 3, 5, 7], [2, 4, 6, 8]])),
        obsp=dict(distances=sparse.csr_array([[0, 0.5], [0, 0]])),
        varp=dict(coexpr=np.eye(3)),
    )


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.int32, np.int64])
@pytest.mark.parametrize('mat_type', [np.asarray, sparse.csr_matrix, sparse.csc_array])
def test_simple(
    py2r: Py2R,
    dtype: np.dtype,
    mat_type: Callable[[np.ndarray, np.dtype], np.ndarray | sparse.spmatrix | sparse.sparray],
) -> None:
    data = mk_ad_simple()
    if data.X is not None:
        data.X = mat_type(data.X, dtype=dtype)
    ex = py2r(anndata2ri, data)
    assert tuple(baseenv['dim'](ex)[::-1]) == data.shape


def krumsiek() -> AnnData:
    adata = sc.datasets.krumsiek11()
    adata.obs_names_make_unique()
    return adata


def check_empty(_: Sexp) -> None:
    pass


def check_pca(ex: Sexp) -> None:
    sce = importr('SingleCellExperiment')
    assert [str(n) for n in sce.reducedDimNames(ex)] == ['PCA']
    pca = sce.reducedDim(ex, 'PCA')
    assert tuple(baseenv['dim'](pca)) == (2, 4)
    assert [str(n) for n in sce.colPairNames(ex)] == ['distances']
    dist = baseenv['as.matrix'](sce.colPair(ex, 'distances', asSparse=True))
    assert list(dist) == [0, 0, 0.5, 0]  # column-major
    assert [str(n) for n in sce.rowPairNames(ex)] == ['coexpr']


datasets = [
    pytest.param(check_empty, (0, 0), AnnData, id='empty'),
    pytest.param(check_pca, (2, 3), mk_ad_simple, id='simple'),
    pytest.param(check_empty, (640, 11), krumsiek, id='krumsiek'),
]


@pytest.mark.parametrize(('check', 'shape', 'dataset'), datasets)
def test_datasets(
    py2r: Py2R,
    check: Callable[[Sexp], None],
    shape: tuple[int, ...],
    dataset: Callable[[], AnnData],
) -> None:
    if dataset is krumsiek:
        filterwarnings('ignore', r'Duplicated obs_names', UserWarning)
        filterwarnings('ignore', r'Observation names are not unique', UserWarning)
    ex = py2r(anndata2ri, dataset())
    assert tuple(baseenv['dim'](ex)[::-1]) == shape
    check(ex)


def test_numpy_pbmc68k(tmp_path: Path) -> None:
    """Not tested above as the pbmc68k dataset has some weird metadata."""
    with localconverter(anndata2ri.converter), catch_warnings(record=True) as logs:
        simplefilter('ignore', DeprecationWarning)
        globalenv['adata'] = pbmc68k_reduced()
        back = globalenv['adata']
    assert len(logs) == 0, [m.message for m in logs]
    # nested R lists in metadata become dicts again, so .uns is writable: #57
    assert isinstance(back.uns['neighbors']['params'], dict)
    back.write_h5ad(tmp_path / 'pbmc.h5ad')


@pytest.mark.parametrize(
    'dtype',
    [
        pytest.param(np.dtype(str), id='U'),
        pytest.param(np.dtypes.StringDType(), id='T-na_unset'),
        pytest.param(np.dtypes.StringDType(na_object=pd.NA), id='T-na_pd'),
        pytest.param(np.dtypes.StringDType(na_object=np.nan), id='T-na_nan'),
        pytest.param(np.dtypes.StringDType(na_object=None), id='T-na_none'),
        pytest.param(np.dtypes.StringDType(na_object='b'), id='T-na_str'),
    ],
)
@pytest.mark.parametrize('shape', [(4,), (2, 2)], ids=['1d', '2d'])
def test_string_dtype(dtype: np.dtype, shape: tuple[int, ...]) -> None:
    has_na = hasattr(dtype, 'na_object')
    values = ['a', 'b', None if has_na else 'c', 'd']  # the 'b' is a real string, not missing
    arr = (
        np.array(values, dtype=np.dtypes.StringDType(na_object=None)).astype(dtype)
        if has_na
        else np.array(values, dtype=dtype)
    ).reshape(shape)

    adata = mk_ad_simple()
    adata.uns['strs'] = arr
    ex = anndata2ri.converter.py2rpy(adata)
    r_arr = importr('S4Vectors').metadata(ex).rx2('strs')

    assert tuple(baseenv['typeof'](r_arr)) == ('character',)
    assert tuple(baseenv['dim'](r_arr)) == shape
    na_mask = pd.isna(np.array(values, dtype=object)).reshape(shape)
    assert list(baseenv['is.na'](r_arr)) == list(na_mask.ravel(order='F'))


@pytest.mark.parametrize('attr', ['X', 'layers', 'obsm'])
def test_dfs(attr: str) -> None:
    """X, layers, obsm can contain dataframes."""
    adata = mk_ad_simple()
    if attr == 'X':
        adata.X = DataFrame(adata.X, index=adata.obs_names)
    elif attr == 'layers':
        adata.layers['X2'] = DataFrame(adata.X, index=adata.obs_names)
    elif attr == 'obsm':
        adata.obsm['X_pca'] = DataFrame(adata.obsm['X_pca'], index=adata.obs_names)
    else:
        pytest.fail('Forgot to add a case')

    with localconverter(anndata2ri.converter):
        globalenv['adata_obsm_pd'] = adata


def test_df_error() -> None:
    adata = mk_ad_simple()
    adata.obsm['stuff'] = DataFrame(dict(a=[1, 2], b=list('ab'), c=[1.0, 2.0]), index=adata.obs_names)
    with pytest.raises(ValueError, match=r"DataFrame contains non-numeric columns \['b'\]"):
        anndata2ri.converter.py2rpy(adata)


@pytest.mark.parametrize('nested_key', [None, 'nested'], ids=['top', 'nested'])
def test_uns_skips_unconvertible_entries(nested_key: str | None) -> None:
    """Unconvertible entries are skipped with a warning, the ones after them are kept."""
    entries = {'bad': None, 'good_int': 42, 'after': 'ok'}
    adata = mk_ad_simple()
    adata.uns = entries if nested_key is None else {nested_key: entries}
    with pytest.warns(NotConvertedWarning) as records:
        ex = anndata2ri.converter.py2rpy(adata)
    r_uns = importr('S4Vectors').metadata(ex)
    if nested_key is not None:
        r_uns = r_uns.rx2(nested_key)

    assert sum(issubclass(r.category, NotConvertedWarning) for r in records) == 1
    assert list(r_uns.names) == ['good_int', 'after']
    assert r_uns.rx2('good_int')[0] == 42
    assert r_uns.rx2('after')[0] == 'ok'


@pytest.mark.parametrize(
    ('categories', 'levels'),
    [
        pytest.param(['a', 'b'], ['a', 'b'], id='str'),
        pytest.param([0, 1], ['0', '1'], id='int'),
        pytest.param([1.0, 0.5], ['1', '0.5'], id='float'),
        pytest.param([False, True], ['FALSE', 'TRUE'], id='bool'),
        pytest.param(pd.to_datetime(['2024-01-01', '2024-06-30']), ['2024-01-01', '2024-06-30'], id='datetime'),
    ],
)
@pytest.mark.parametrize('ordered', [False, True])
def test_categorical_obs(categories: list[object], levels: list[str], *, ordered: bool) -> None:
    """R factor levels are strings, so non-string categories get formatted the way R does."""
    adata = mk_ad_simple()
    adata.obs['cat'] = pd.Categorical.from_codes([1, -1], categories, ordered=ordered)
    col_data = importr('SummarizedExperiment').colData(anndata2ri.converter.py2rpy(adata))
    col = baseenv['$'](col_data, 'cat')

    assert list(baseenv['levels'](col)) == levels
    assert baseenv['as.character'](col)[0] == levels[1]
    assert list(baseenv['is.na'](col)) == [False, True]
    assert bool(baseenv['is.ordered'](col)[0]) is ordered
