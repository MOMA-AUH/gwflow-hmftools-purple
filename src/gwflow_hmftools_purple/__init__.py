"""Paired PURPLE copy-number fitting for gwflow."""

from .inputs import PurpleReference, PurpleVariants
from .task import purple

__all__ = ["PurpleReference", "PurpleVariants", "purple"]
