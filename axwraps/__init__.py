"""Globally consistent wrap numbers, whole sheets and spiral-fit inputs for Herculaneum scrolls, from the surface prediction alone."""
import os

if "PYTORCH_ALLOC_CONF" not in os.environ:  # large pieces of the memory of a graphics card stay whole, so that the networks fit on a small one; PyTorch reads it when it first uses the card
    os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "max_split_size_mb:512")

from .axis import Axis
from .region import Wraps
from .volume import Volume, open_volume

__version__ = "1.2.1"
__all__ = ["Axis", "Volume", "Wraps", "open_volume"]
