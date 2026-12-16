"""«Cómo una célula se vuelve cancerosa» (#68): un texto de «Genes reales», no un tipo de célula más.

Aquí solo están el orden de los apartados, los genes de serie que sirven de ejemplo y las fuentes;
los textos van en i18n (cancer_cells.*). Divulgación: ni síntomas, ni diagnóstico, ni tratamientos.
"""

SECTIONS = ("different", "genes", "causes", "steps", "inherited", "tumors")

# Las tres clases de genes («drivers» en la página del NCI), con los de serie que son un ejemplo.
# Van debajo del apartado «genes».
ROLES = {
    "accelerator": ("ABL1", "BCR"),         # protooncogén (ABL1); con BCR, la fusión BCR-ABL1
    "brake": ("TP53",),                     # supresor de tumores
    "repair": ("BRCA1", "BRCA2"),           # reparación del ADN
}

SOURCES = (
    "https://www.cancer.gov/about-cancer/understanding/what-is-cancer",
    "https://www.cancer.gov/about-cancer/causes-prevention/genetics",
    "https://www.cancer.gov/about-cancer/causes-prevention/risk/infectious-agents",
)


def role_of(symbol: str) -> str | None:
    """'TP53' -> 'brake'; None si el gen no sale en este texto."""
    return next((role for role, symbols in ROLES.items() if symbol.upper() in symbols), None)
