"""Enfermedades a las que ClinVar ha cambiado el nombre.

    canonical("Sickle cell-hemoglobin SS disease")   # 'Hb SS disease'
    other_names("Hb SS disease")                     # ['Sickle cell-hemoglobin SS disease']

Los textos (texts/*.json), los datos de curated.py y parte del emparejado con ChEMBL y Orphanet
van por el nombre en inglés. En diciembre de 2026 ClinVar cambió unos cien nombres de golpe, y
al regenerar el catálogo esas enfermedades perdían su traducción, sus notas y sus fármacos
(tarjeta #52). En la base de datos se guarda siempre el nombre que da ClinVar; esta tabla solo
sirve para encontrar lo que está escrito con el otro.

La lista se sacó comparando los dos catálogos: mismo código MONDO o mismo registro RCV de
ClinVar, y revisada a mano. Para añadir una: nombre nuevo -> nombre con el que está en
texts/*.json y en curated.py.
"""

# nombre actual de ClinVar -> nombre de antes (el de los textos y curated.py)
RENAMED = {
    "Adenocarcinoma of anogenital mammary-like glands": "Vulvar adenocarcinoma of mammary gland type",
    "Adenocarcinoma of breast": "Breast adenocarcinoma",
    "Adenocarcinoma of large intestine": "Adenocarcinoma of the large intestine",
    "Adenocarcinoma of lung": "Lung adenocarcinoma",
    "Adenocarcinoma of pancreas": "Pancreatic adenocarcinoma",
    "Adrenal carcinoma": "Adrenal cortex carcinoma",
    "Alpha thalassemia spectrum": "alpha Thalassemia",
    "Anaplastic large cell medulloblastoma": "Anaplastic/large cell medulloblastoma",
    "Anaplastic thyroid carcinoma": "Thyroid gland undifferentiated (anaplastic) carcinoma",
    "Arrhythmogenic right ventricular dysplasia": "Arrhythmogenic right ventricular cardiomyopathy",
    "Atypical hemolytic uremic syndrome": "Atypical hemolytic-uremic syndrome",
    "Atypical teratoid/rhabdoid tumor": "Atypical teratoid rhabdoid tumor",
    "B-cell chronic lymphocytic leukemia/small lymphocytic lymphoma": "B-cell chronic lymphocytic leukemia",
    "Benign choroid plexus papilloma": "Choroid plexus papilloma",
    "Beta plus thalassemia": "BETA-PLUS-THALASSEMIA",
    "Beta thalassemia": "beta Thalassemia",
    "Bleeding": "Hemorrhage",
    "Carcinoma of breast": "Breast carcinoma",
    "Clear cell renal cell carcinoma": "Clear cell carcinoma of kidney",
    "Congenital bilateral aplasia of vas deferens":
        "Congenital bilateral aplasia of vas deferens from CFTR mutation",
    "Congenital hemolytic anemia": "Familial hemolytic anemia",
    "Congenital hypoplastic anemia": "Diamond-Blackfan anemia",
    "Decreased hearing": "Hearing impairment",
    "Deficiency of glucose-6-phosphate dehydrogenase": "G6PD deficiency",
    "Delta beta thalassemia": "Delta-beta-thalassemia",
    "Diffuse large B-cell lymphoma": "Malignant lymphoma, large B-cell, diffuse",
    "Diffuse midline glioma, point mutation K27M in histone H3": "Diffuse midline glioma, H3 K27M-mutant",
    "Dilated cardiomyopathy": "Primary dilated cardiomyopathy",
    "Disorder of muscle": "Myopathy",
    "Diverticular disease of colon": "Colonic diverticula",
    "Ductal carcinoma in situ of breast": "Ductal carcinoma in situ",
    "Electromyogram abnormal": "EMG abnormality",
    "Embryonal neoplasm with multilayered rosettes": "Embryonal tumor with multilayered rosettes",
    "Embryonal sarcoma of liver": "Undifferentiated embryonal sarcoma of the liver",
    "Exercise induced muscle fatigue": "Exercise-induced muscle fatigue",
    "Exercise induced myalgia": "Exercise-induced myalgia",
    "Exophthalmos": "Proptosis",
    "Factor IX deficiency": "Hereditary factor IX deficiency disease",
    "Familial Alzheimer disease of late onset": "Alzheimer disease 2",
    "Familial defective apolipoprotein B-100": "Hypercholesterolemia, autosomal dominant, type B",
    "Familial hypercholesterolemia - homozygous": "Homozygous familial hypercholesterolemia",
    "Focal onset epileptic seizure": "Focal-onset seizure",
    "Fredrickson type IIa hyperlipoproteinemia": "Hypercholesterolemia, familial, 1",
    "G-6-PD class I variant anemia": "Anemia, nonspherocytic hemolytic, due to G6PD deficiency",
    "Germ cell neoplasm of testis": "Germ cell tumor of testis",
    "Hereditary breast and ovarian cancer syndrome": "Hereditary breast ovarian cancer syndrome",
    "Hereditary nonspherocytic hemolytic anemia": "Congenital nonspherocytic hemolytic anemia",
    "Hereditary progressive muscular dystrophy": "Progressive muscular dystrophy",
    "HNPCC - hereditary nonpolyposis colon cancer": "Hereditary nonpolyposis colon cancer",
    "Hodgkin lymphoma": "Classic Hodgkin lymphoma",
    "Homozygous beta thalassemia": "Beta-thalassemia major",
    "Hypertrophy of muscle of calf": "Calf muscle hypertrophy",
    "Infantile fibrosarcoma": "Congenital fibrosarcoma",
    "Infertile": "Infertility disorder",
    "Infiltrating duct carcinoma": "Infiltrating duct carcinoma of breast",
    "Invasive carcinoma of breast": "Invasive breast carcinoma",
    "Male breast carcinoma": "Carcinoma of male breast",
    "Malignant dysgerminoma": "Dysgerminoma",
    "Malignant germ cell neoplasm": "Malignant germ cell tumor",
    "Malignant lymphoma": "Lymphoma",
    "Malignant melanoma": "Melanoma",
    "Malignant neoplasm of breast": "Malignant tumor of breast",
    "Malignant neoplasm of cervix uteri": "Cervical cancer",
    "Malignant neoplasm of endometrium of corpus uteri": "Endometrial cancer",
    "Malignant neoplasm of esophagus": "Malignant tumor of esophagus",
    "Malignant neoplasm of gallbladder": "Gallbladder cancer",
    "Malignant neoplasm of lung": "Lung cancer",
    "Malignant neoplasm of ovary": "Ovarian cancer",
    "Malignant neoplasm of pancreas": "Malignant tumor of pancreas",
    "Malignant neoplasm of peritoneum": "Peritoneum cancer",
    "Malignant neoplasm of prostate": "Prostate cancer",
    "Malignant neoplasm of stomach": "Gastric cancer",
    "Malignant neoplasm of urinary bladder": "Malignant tumor of urinary bladder",
    "Malignant tumor, fusiform cell type": "Malignant spindle cell neoplasm",
    "Mild hereditary factor VIII deficiency disease": "Mild hemophilia A",
    "Neoplasm of breast": "Breast neoplasm",
    "Neoplasm of colon": "Colonic neoplasm",
    "Neoplasm of ovary": "Ovarian neoplasm",
    "Neoplasm of prostate": "Prostate neoplasm",
    "Osteosarcoma of bone": "Bone osteosarcoma",
    "Phyllodes tumor of breast": "Breast phyllodes tumor",
    "Polyp of large intestine": "Colorectal polyposis",
    "Polyp of nasal cavity": "Nasal polyposis",
    "Progressive weakness of muscle": "Progressive muscle weakness",
    "Progressive weakness of proximal muscle": "Progressive proximal muscle weakness",
    "Pseudosarcomatous carcinoma of lung": "Lung sarcomatoid carcinoma",
    "Ptosis of eyelid": "Ptosis",
    "Red blood cell disorder": "Erythrocyte disorder",
    "Severe hereditary factor VIII deficiency disease": "Severe hemophilia A",
    "Sex cord tumor of ovary": "Ovarian sex cord-stromal tumor",
    "Shoulder girdle weakness": "Shoulder girdle muscle weakness",
    "Sickle cell-hemoglobin SS disease": "Hb SS disease",
    "Spasm": "Muscle spasm",
    "Squamous cell carcinoma of head and neck": "Squamous cell carcinoma of the head and neck",
    "Squamous cell carcinoma of lung": "Squamous cell lung carcinoma",
    "Stenosis of duodenum": "Duodenal stenosis",
    "Tendency to bleed": "Abnormal bleeding",
    "Thrombocytopenic disorder": "Thrombocytopenia",
    "Tracheoesophageal fistula": "Esophageal atresia/tracheoesophageal fistula",
    "Well-differentiated neuroendocrine tumor of pancreas": "Neuroendocrine tumor of pancreas",
}

_OTHERS: dict[str, list[str]] = {}
for _new, _old in RENAMED.items():
    _OTHERS.setdefault(_old.lower(), []).append(_new)
    _OTHERS.setdefault(_new.lower(), []).append(_old)


def canonical(name: str | None) -> str | None:
    """El nombre con el que están los textos y curated.py; si no ha cambiado, el mismo."""
    return RENAMED.get(name, name)


def other_names(name: str | None) -> list[str]:
    """Los demás nombres de esa enfermedad, sin distinguir mayúsculas (ChEMBL dice 'lymphoma')."""
    return list(_OTHERS.get((name or "").lower(), []))
