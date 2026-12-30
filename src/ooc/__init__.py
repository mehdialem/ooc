"""Spectral classification and multiplicative partitioning of S_{n,w} for OOC design."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("ooc")
except PackageNotFoundError:  # running from a source tree without installing
    __version__ = "0+unknown"


from ooc.bounds import johnson_bound
from ooc.clique import OOC, construct_ooc, find_optimal_ooc, max_clique, search_ooc
from ooc.correlation import (
    autocorrelation,
    cross_correlation,
    max_autocorrelation,
    max_cross_correlation,
)
from ooc.cross_table import CrossCorrelationTable
from ooc.graph import CompatibilityGraph
from ooc.multiplicative import (
    MultiplicativeClass,
    MultiplicativePartition,
    act,
    euler_phi,
    num_classes_burnside,
    num_classes_prime,
    orbit,
    stabilizer,
    units,
)
from ooc.sequence_space import (
    SequenceSpace,
    binary_to_positions,
    cyclic_representative,
    positions_to_binary,
)

__all__ = [
    "__version__",
    "OOC",
    "construct_ooc",
    "find_optimal_ooc",
    "max_clique",
    "search_ooc",
    "CompatibilityGraph",
    "CrossCorrelationTable",
    "MultiplicativeClass",
    "MultiplicativePartition",
    "SequenceSpace",
    "act",
    "autocorrelation",
    "binary_to_positions",
    "cross_correlation",
    "cyclic_representative",
    "euler_phi",
    "johnson_bound",
    "max_autocorrelation",
    "max_cross_correlation",
    "num_classes_burnside",
    "num_classes_prime",
    "orbit",
    "positions_to_binary",
    "stabilizer",
    "units",
]
