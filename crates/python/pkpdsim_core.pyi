from collections.abc import Sequence

__version__: str
AP_PKA: float
MAX_BYTES: int

def build_model(xml: str) -> str: ...
def merge_unit_definitions(xml: str) -> str: ...
def rodgers_rowland(
    compound: str,
    logp: float,
    pka: Sequence[float],
    fu: float,
    bp: float | None,
    hct: float,
    tissues: Sequence[object],
    constants: dict[str, float],
) -> list[float]: ...

class ModelTemplate:
    def __init__(self, xml: str) -> None: ...
    @property
    def parameters(self) -> list[str]: ...
    def render(self, values: dict[str, float]) -> str: ...
