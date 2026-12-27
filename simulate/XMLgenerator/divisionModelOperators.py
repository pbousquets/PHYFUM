"""Fixed six-cell calibration for the three division-model proposals."""

import math
from xml.sax.saxutils import quoteattr


DEFAULT_WEIGHT = 3.0

# Medians over all passing S = 6 pairs in runPairCalibration.R (calibration.csv).
# Forward pairs follow the report, not the integer order of the model selector.
# Each row contains the height coefficient b and replacement-rate multiplier k.
CALIBRATION = {
    "C-D": (0.240510758950356, 0.966781051256642),
    "C-S": (0.553271748222581, 0.928423982281605),
    "C-B": (0.168592479300695, 0.853762287642272),
    "D-S": (0.318576723525946, 0.957159311408921),
    "D-B": (-0.0383561972854938, 0.875229907605067),
    "S-B": (-0.31779884705323, 0.907415021705285),
}


# Keep the total scheduling weight on the two active moves in a 1:2 ratio.
def division_model_operators(likelihood_id: str, weight: float = DEFAULT_WEIGHT, indent: str = None, unit: str = "    ") -> str:
    if not math.isfinite(weight) or weight / 3 <= 0:
        raise ValueError("Total division-model operator weight must be finite and positive")
    # Yattag indents active tags itself but preserves the contents of XML comments.
    auto_indent = indent is None
    if auto_indent:
        indent = 2 * unit
    b = " ".join(str(height) for height, _ in CALIBRATION.values())
    k = " ".join(str(scale) for _, scale in CALIBRATION.values())
    reference = f'<modelAveragingCenancestorTreeLikelihood idref={quoteattr(likelihood_id)}/>'

    # Each block can be enabled independently, with its own operator log entry.
    def block(mode: str, share: float, coefficients: str = "") -> str:
        return (
            f'{indent}<divisionModelOperator mode="{mode}" weight="{share}"{coefficients}>\n'
            f"{indent}{unit}{reference}\n"
            f"{indent}</divisionModelOperator>\n"
        )

    active = (
        f"{indent}<!-- S = 6 coefficients in order {' '.join(CALIBRATION)}. "
        "C = Cloning, D = Double-split, S = Split-double, B = Budding. -->\n"
        + block("selector", weight / 3)
        + block("heights", 2 * (weight / 3), f' b="{b}"')
        + f"{indent}<!-- If enabling the joint move, rebalance the three weights to total {weight}. -->\n"
    )
    disabled = (
        f"{indent}<!--\n"
        + block("joint", weight / 2, f'\n{indent}{unit}b="{b}"\n{indent}{unit}k="{k}"')
        + f"{indent}-->\n"
    )
    if auto_indent:
        return "".join(line.strip() for line in active.splitlines()) + disabled.strip()
    return active + disabled
