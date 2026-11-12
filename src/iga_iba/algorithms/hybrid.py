"""Chapter 3: proposed hybrid architecture; stage order is not yet defined."""

from iga_iba.types import ExpressionData, OptimizationResult

from .base import Optimizer


class HybridIGAIBA(Optimizer):
    """TODO: stage scheduling, handoff, shared budget and final result selection."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        raise NotImplementedError("Define the IGA–IBA data flow before implementing the hybrid.")
