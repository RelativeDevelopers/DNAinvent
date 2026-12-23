"""Interfaz de consola. Aquí (y solo aquí) hay input(), print() y colores.

Ningún texto está escrito en este archivo: todo sale de i18n/locales/<idioma>.json
a través de tr("clave"). Para añadir un idioma basta con crear otro JSON.
"""

import re
import sys
import textwrap
from itertools import zip_longest

from colorama import Fore, Style, init

from dnainvent import (DNAinventError, alignment, anatomy, bits, cancer_cells, cell_chemistry,
                       cell_perturbations, crispr, karyotype, sequences, tools)
from dnainvent.anatomy import cards as body_cards
from dnainvent.anatomy import cell_families
from dnainvent.anatomy.systems import SYSTEMS
from dnainvent.constants import AMINO_ACID_CODES
from dnainvent.database import cards, default_path, open_database, protein3d, queries, texts
from dnainvent.database.catalog import CatalogTooOld, catalog_path, open_catalog
from dnainvent.database.chembl import ChEMBLProvider
from dnainvent.database.clinvar import ClinVarProvider
from dnainvent.database.ncbi import HUMAN, NCBIProvider
from dnainvent.database.variants import locate, side_by_side, three_letter
from dnainvent.protein import ligands as ligand_tools
from dnainvent.protein.clients.rcsb import RCSB
from dnainvent.protein import confidence, pipeline
from dnainvent.protein.cache import key_for
from dnainvent.protein.classify import Category, Thresholds
from dnainvent.protein.clients.afdb import AlphaFoldDB
from dnainvent.protein.clients.blast import BlastClient, blast_email
from dnainvent.protein.compare import moved
from dnainvent.protein.predictors.esmfold import ESMFold
from dnainvent.validation import validate_bits, validate_dna, validate_rna
from i18n import DEFAULT_LANGUAGE, Translator, available_languages

from . import launcher, settings

BASE_COLORS = {"A": Fore.YELLOW, "C": Fore.BLUE, "G": Fore.GREEN, "T": Fore.RED}
CATEGORY_COLORS = {Category.IDENTICAL: Fore.GREEN, Category.VERY_SIMILAR: Fore.CYAN,
                   Category.DISTANT_RELATIVE: Fore.YELLOW, Category.INVENTED: Fore.MAGENTA}
OTHER_HITS = 5            # parecidos que se enseñan además del principal
MAX_MUTATIONS = 15        # mutaciones que se enumeran (el resto se cuentan)
MOST_DIFFERENT = 5        # zonas de forma más distinta que se enseñan
DEVIATION_SHOWN = 2.0     # Å: por debajo de esto no se considera que la zona cambie
PERMUTATION_WARNING = 10_000
ALIGNMENT_WARNING = 4_000_000   # unas 2.000 x 2.000 bases
LINE_WIDTH = 60
VARIANTS_SHOWN = 20       # variantes que se enumeran al buscar
DISEASES_SHOWN = 10       # enfermedades en la ficha de un gen
DRUGS_SHOWN = 15          # fármacos en una lista
DISEASES_WITH_DRUGS = 5   # al importar un gen, de cuántas de sus enfermedades se buscan fármacos
POCKET_SHOWN = 15         # aminoácidos del bolsillo de un fármaco

# Las claves de i18n de las clasificaciones de ClinVar y de las acciones de ChEMBL están en el
# núcleo (cards), para que la web use las mismas.
ACTION_KEYS = cards.ACTION_KEYS
SIGNIFICANCE_KEYS = cards.SIGNIFICANCE_KEYS
SIGNIFICANCE_COLORS = {"pathogenic": Fore.RED, "likely_pathogenic": Fore.RED,
                       "pathogenic_likely_pathogenic": Fore.RED, "oncogenic": Fore.RED,
                       "likely_oncogenic": Fore.RED, "pathogenic_low_penetrance": Fore.RED,
                       "likely_pathogenic_low_penetrance": Fore.RED, "tier_1": Fore.RED, "uncertain": Fore.YELLOW,
                       "conflicting": Fore.YELLOW, "likely_benign": Fore.GREEN,
                       "benign": Fore.GREEN, "benign_likely_benign": Fore.GREEN,
                       "protective": Fore.CYAN, "risk_factor": Fore.MAGENTA}

tr = Translator(DEFAULT_LANGUAGE)


# ---------- Utilidades de entrada y salida ----------

def error(text: str):
    print(Fore.RED + text + Style.RESET_ALL)


def warning(text: str):
    print(Fore.YELLOW + text + Style.RESET_ALL)


def ask_sequence(prompt_key: str, validator, hint_key: str | None = None) -> str:
    """Pide una secuencia hasta que sea válida."""
    while True:
        text = input(tr(prompt_key))
        try:
            seq = validator(text)
            print(tr("common.sequence_length", length=len(seq)))
            return seq
        except DNAinventError as exc:
            message = tr.error(exc)
            if hint_key and "T" in text.upper():
                message += " " + tr(hint_key)
            error(message)


def ask_dna(prompt_key: str = "prompts.dna") -> str:
    return ask_sequence(prompt_key, validate_dna)


def ask_rna() -> str:
    # Si el usuario escribe ADN (con T), se le sugiere transcribirlo antes.
    return ask_sequence("prompts.rna", validate_rna, hint_key="translate.is_dna_hint")


def ask_int(prompt: str, minimum: int = 0, maximum: int | None = None,
            default: int | None = None) -> int:
    while True:
        text = input(prompt).strip()
        if not text and default is not None:
            return default
        try:
            value = int(text)
            if value >= minimum and (maximum is None or value <= maximum):
                return value
        except ValueError:
            pass
        if maximum is None:
            error(tr("common.int_minimum", minimum=minimum))
        else:
            error(tr("common.int_between", minimum=minimum, maximum=maximum))


def confirm(question_key: str, **params) -> bool:
    answer = input(tr(question_key, **params) + tr("common.confirm_suffix")).strip().lower()
    return answer in tr("common.yes_answers").split(",")


def print_labeled(rows: list[tuple[str, str]], indent: str = ""):
    """Imprime pares (clave de etiqueta, valor) con las etiquetas alineadas."""
    labels = [tr(key) for key, _ in rows]
    width = max(len(label) for label in labels) + 1
    for label, (_, value) in zip(labels, rows):
        print(f"{indent}{label:<{width}}{value}")


def highlight(seq: str, positions: list[int], length: int) -> str:
    """Resalta en cian los fragmentos que empiezan en positions."""
    out, last = [], 0
    for pos in positions:
        out.append(seq[last:pos])
        out.append(Fore.CYAN + seq[pos:pos + length] + Style.RESET_ALL)
        last = pos + length
    out.append(seq[last:])
    return "".join(out)


def color_dna(dna: str) -> str:
    return "".join(BASE_COLORS[b] + b for b in dna) + Style.RESET_ALL


def color_bits(bit_string: str) -> str:
    """Bits agrupados de 2 en 2 con el color de la base que representan."""
    return " ".join(BASE_COLORS[base] + block
                    for block, base in zip(bits.split_blocks(bit_string),
                                           sequences.from_binary(bit_string))) + Style.RESET_ALL


# ---------- Menú principal ----------

def option_complement():
    dna = ask_dna()
    print("\n" + tr("complement.helix"))
    print(f"  5'-{dna}-3'")
    print(f"     {'|' * len(dna)}")
    print(f"  3'-{sequences.complement(dna)}-5'")
    print("\n" + tr("complement.reverse"))
    print(Fore.CYAN + f"  5'-{sequences.reverse_complement(dna)}-3'" + Style.RESET_ALL)
    print()
    if confirm("microscope.offer"):
        explore_in_3d(dna)


def option_transcribe():
    print(sequences.transcribe(ask_dna()))


def option_translate():
    rna = ask_rna()
    result = sequences.translate(rna)

    if not result.has_start:
        warning(tr("translate.no_start"))
        return

    # Marco de lectura en cian y codón de parada en rojo.
    stop_len = 3 if result.is_complete else 0
    orf_end = result.end - stop_len
    print(rna[:result.start]
          + Fore.CYAN + rna[result.start:orf_end]
          + Fore.RED + rna[orf_end:result.end] + Style.RESET_ALL
          + rna[result.end:])

    print("\n" + tr("translate.start_at", position=result.start + 1))
    if result.is_complete:
        print(tr("translate.stop_at", codon=result.stop_codon, position=orf_end + 1))
    else:
        warning(tr("translate.no_stop"))

    print("\n" + tr("translate.protein", count=len(result.protein), protein=result.protein))
    for aa, count in sequences.count_amino_acids(result.protein).most_common():
        print(f"  {tr.amino_acid(aa):<22} x{count}")


def paint_target(dna: str, target: crispr.Target) -> str:
    """Protoespaciador en cian, PAM en magenta y el corte marcado con una barra roja."""
    out = []
    for index, base in enumerate(dna):
        if index == target.cut:
            out.append(Fore.RED + Style.BRIGHT + "|" + Style.RESET_ALL)
        if target.start <= index < target.end:
            out.append(Fore.CYAN + base)
        elif target.pam_start <= index < target.pam_end:
            out.append(Fore.MAGENTA + base)
        else:
            out.append(Style.RESET_ALL + base)
    return "".join(out) + Style.RESET_ALL


def show_protein_effect(before: str, after: str):
    """Traduce la hebra antes y después de editar para ver el efecto en la proteína."""
    old = sequences.translate(sequences.transcribe(before))
    new = sequences.translate(sequences.transcribe(after))
    if not old.has_start and not new.has_start:
        print("  " + tr("crispr.no_atg"))
        return
    width = max(len(tr("crispr.before")), len(tr("crispr.after"))) + 1
    print(f"  {tr('crispr.before'):<{width}}{old.protein or '-'}")
    print(f"  {tr('crispr.after'):<{width}}{new.protein or '-'}")
    if old.protein == new.protein:
        print("  " + tr("crispr.unchanged"))


def describe_edit(edit: crispr.Edit) -> str:
    # Posiciones contadas desde 1, como en biología.
    first, last = edit.position + 1, edit.position + len(edit.deleted)
    if edit.kind == "insertion":
        return tr("crispr.insertion", count=len(edit.inserted), bases=edit.inserted,
                  before=edit.position, after=edit.position + 1)
    if edit.kind == "deletion":
        return tr("crispr.deletion", count=len(edit.deleted), bases=edit.deleted,
                  first=first, last=last)
    return tr("crispr.substitution", deleted=edit.deleted, inserted=edit.inserted,
              first=first, last=last)


def option_crispr():
    dna = ask_dna()
    guide_length = ask_int(tr("prompts.guide_length", default=crispr.GUIDE_LENGTH),
                           minimum=crispr.CUT_OFFSET + 1, default=crispr.GUIDE_LENGTH)

    # 1) Buscar dianas
    targets = crispr.find_targets(dna, guide_length)
    if not targets:
        warning(tr("crispr.no_targets", length=guide_length))
        return

    print("\n" + tr("crispr.found", count=len(targets)))
    for number, t in enumerate(targets, start=1):
        print(f"  {number:>2}] " + tr("crispr.target", strand=t.strand, cut=f"{t.cut:>4}",
                                      guide=t.guide_rna, pam=t.pam))
    choice = ask_int(tr("prompts.choose_target"), minimum=1, maximum=len(targets))
    target = targets[choice - 1]

    # 2) Cortar
    print("\n" + tr("crispr.cut_here"))
    print("  " + paint_target(dna, target))

    # 3) Reparar
    print("\n" + tr("crispr.repair_question"))
    print("  1] " + tr("crispr.nhej"))
    print("  2] " + tr("crispr.hdr"))
    repair = ask_int(tr("common.choose_option"), minimum=1, maximum=2)

    if repair == 1:
        edit = crispr.repair_nhej(dna, target.cut)
    else:
        insert = ask_dna("prompts.insert")
        edit = crispr.repair_hdr(dna, target.cut, insert)
        left, _, right = crispr.donor_template(dna, target.cut, insert)
        print("\n" + tr("crispr.donor"))
        print("  " + Style.DIM + left + Style.RESET_ALL + Fore.GREEN + insert
              + Style.RESET_ALL + Style.DIM + right + Style.RESET_ALL)

    # Resultado
    print("\n" + tr("crispr.result", change=describe_edit(edit)))
    show_alignment(alignment.align(edit.original, edit.edited))
    if edit.frameshift:
        warning(tr("crispr.frameshift"))
    else:
        print(tr("crispr.in_frame"))
    print("\n" + tr("crispr.protein_effect"))
    show_protein_effect(edit.original, edit.edited)


def option_binary():
    dna = ask_dna()
    bit_string = sequences.to_binary(dna)
    print(color_bits(bit_string))
    print("\n" + tr("binary.summary", bases=len(dna), bits=len(bit_string),
                    bytes=tr.decimal(len(bit_string) / 8, 3, trim=True)))
    print(tr("binary.text_size", bits=len(dna) * 8))


def option_from_binary():
    bit_string = ask_sequence("prompts.binary", validate_bits)
    print(color_dna(sequences.from_binary(bit_string)))


def option_microscope():
    explore_in_3d(ask_dna())


def explore_in_3d(dna: str):
    """Elige el tramo (si la secuencia es larga) y abre el microscopio en otra ventana."""
    from dnainvent.scene.limits import RECOMMENDED_PAIRS   # no necesita NumPy

    missing = launcher.missing_dependencies()
    if missing:
        error(tr("microscope.missing", packages=missing))
        print(tr("microscope.install"))
        return
    start, count = 0, len(dna)
    if len(dna) > RECOMMENDED_PAIRS:
        print(tr("microscope.long", length=len(dna), maximum=RECOMMENDED_PAIRS))
        start = ask_int(tr("microscope.ask_start"), minimum=1, maximum=len(dna), default=1) - 1
        count = min(RECOMMENDED_PAIRS, len(dna) - start)
    print(tr("microscope.window", first=start + 1, last=start + count, length=len(dna)))
    launcher.open_microscope(dna, start, count, tr.language)
    print(tr("microscope.opening"))


def option_protein():
    """Del ADN a la proteína: marco de lectura, BLAST, caso, estructura natural (AlphaFold DB)
    y, si no es idéntica a una real, la predicción de la tuya (ESMFold) y la comparación."""
    dna = ask_dna()
    email = blast_email()
    print(tr("protein.email.using", email=email))
    try:
        report = pipeline.analyze(dna, BlastClient(email), AlphaFoldDB(), ESMFold(),
                                  progress=ProgressPrinter())
    except DNAinventError as exc:
        print()
        error(tr.error(exc))
        return
    print()
    show_protein_report(report)
    if report.structure or report.prediction:
        if confirm("protein.save_offer"):
            save_structures(report)
        if confirm("protein.microscope_offer"):
            explore_protein_in_3d(report)


def explore_protein_in_3d(report: pipeline.ProteinReport):
    """Prepara la sesión (la natural y/o la tuya) y abre el microscopio en otra ventana."""
    from dnainvent.protein.session import panels_for, write_session
    from dnainvent.scene.limits import RECOMMENDED_RESIDUES

    missing = launcher.missing_dependencies()
    if missing:
        error(tr("microscope.missing", packages=missing))
        print(tr("microscope.install"))
        return
    main = report.structure if report.structure is not None else report.prediction
    length = len(main.residues())
    start = 0
    if length > RECOMMENDED_RESIDUES:
        print(tr("protein.microscope.long", length=length, maximum=RECOMMENDED_RESIDUES))
        start = ask_int(tr("protein.microscope.ask_start"), minimum=1, maximum=length,
                        default=1) - 1
    count = min(RECOMMENDED_RESIDUES, length - start)
    natural = (f"{report.best.description} · {report.best.accession}" if report.best
               else report.entry.model_id if report.entry else "")
    labels = {"natural": natural,
              "yours": tr("protein.microscope.yours", predictor=report.predictor)}
    session = write_session(panels_for(report, labels, start, count))
    print(tr("protein.microscope.window", first=start + 1, last=start + count, length=length))
    launcher.open_protein_microscope(session, tr.language)
    print(tr("microscope.opening"))


class ProgressPrinter:
    """Cada paso en su línea; mientras BLAST trabaja, un punto por cada consulta."""

    def __init__(self):
        self.dots = False

    def __call__(self, key: str, data: dict):
        if key == "protein.stage.waiting":
            print(("." if self.dots else " ."), end="", flush=True)
            self.dots = True
            return
        self.dots = False
        if "database" in data:
            data = {**data, "database": tr(f"protein.databases.{data['database']}")}
        print("\n" + tr(key, **data), end="", flush=True)


def show_protein_report(report: pipeline.ProteinReport):
    orf = report.orf
    stop = (tr("protein.report.complete", codon=orf.stop_codon) if orf.is_complete
            else tr("protein.report.incomplete"))
    print("\n" + tr("protein.report.orf", frame=orf.label, start=orf.start + 1, end=orf.end,
                    length=report.dna_length, count=orf.length, stop=stop))
    print(tr("protein.report.protein"))
    for start in range(0, len(report.protein), LINE_WIDTH):
        print("  " + report.protein[start:start + LINE_WIDTH])

    color = CATEGORY_COLORS[report.category]
    key = report.category.i18n_key
    limits = Thresholds()
    thresholds = {"high": tr.decimal(limits.very_similar_identity, 0),
                  "low": tr.decimal(limits.distant_identity, 0)}
    print("\n" + tr("protein.report.category") + " " + color + Style.BRIGHT
          + tr(f"{key}.name") + Style.RESET_ALL)
    print("  " + tr(f"{key}.description", **thresholds))

    if report.best is not None:
        print("\n" + tr("protein.report.best"))
        print("  " + describe_hit(report.best))
        print("  " + tr("protein.report.identity", identity=tr.decimal(report.best.identity, 1),
                        query=tr.decimal(report.best.query_coverage, 0),
                        subject=tr.decimal(report.best.subject_coverage, 0),
                        evalue=tr.sci(report.best.evalue)))
        if report.category is not Category.IDENTICAL:
            show_blast_alignment(report.best)
        others = [h for h in report.hits if h is not report.best][:OTHER_HITS]
        if others:
            print("\n" + tr("protein.report.others"))
            for hit in others:
                print(f"  {tr.decimal(hit.identity, 1):>5} %  {describe_hit(hit)}")
    elif report.database is not None:
        print("\n" + tr("protein.report.none",
                        database=tr(f"protein.databases.{report.database}")))

    if report.structure is not None:
        show_structure_summary(report)
    if report.prediction is not None:
        show_prediction_summary(report)
    if report.comparison is not None:
        show_comparison(report)
    if report.warnings:
        print("\n" + tr("protein.report.warnings"))
        for warning_key, data in report.warnings:
            if "plddt" in data:
                data = {**data, "plddt": tr.decimal(data["plddt"], 1)}
            warning("  - " + tr(warning_key, **data))


def describe_hit(hit) -> str:
    parts = [Fore.CYAN + hit.accession + Style.RESET_ALL, hit.description, hit.organism]
    if hit.gene:
        parts.append(tr("protein.report.gene", gene=hit.gene))
    return " · ".join(part for part in parts if part)


def show_blast_alignment(hit):
    print("\n" + tr("protein.report.alignment"))
    for start in range(0, len(hit.query_aligned), LINE_WIDTH):
        end = start + LINE_WIDTH
        print("  " + hit.query_aligned[start:end])
        print("  " + hit.markup[start:end])
        print("  " + hit.hit_aligned[start:end])
        print()


def show_confidence(structure):
    for _, band, _ in confidence.BANDS:
        print(f"  {tr(f'protein.confidence.{band}')}: {confidence.counts(structure)[band]}")


def show_structure_summary(report: pipeline.ProteinReport):
    entry = report.entry
    print("\n" + tr("protein.report.structure", model=entry.model_id, version=entry.version,
                    plddt=tr.decimal(confidence.mean(report.structure), 1)))
    show_confidence(report.structure)
    print(tr("protein.report.citation"))


def show_prediction_summary(report: pipeline.ProteinReport):
    print("\n" + tr("protein.report.prediction", predictor=report.predictor,
                    plddt=tr.decimal(confidence.mean(report.prediction), 1)))
    show_confidence(report.prediction)
    print(tr("protein.report.prediction_citation", predictor=report.predictor))


def show_comparison(report: pipeline.ProteinReport):
    c = report.comparison
    print("\n" + tr("protein.report.comparison", accession=report.best.accession))
    if c.differences:
        labels = [d.label for d in c.differences[:MAX_MUTATIONS]]
        if len(c.differences) > MAX_MUTATIONS:
            labels.append(tr("protein.report.differences_more",
                             count=len(c.differences) - MAX_MUTATIONS))
        key = ("protein.report.differences_distant"
               if report.category is Category.DISTANT_RELATIVE else "protein.report.differences")
        print("  " + tr(key, count=len(c.differences), list=", ".join(labels)))
    else:
        print("  " + tr("protein.report.no_differences"))
    if c.insertions or c.deletions:
        print("  " + tr("protein.report.indels", insertions=c.insertions, deletions=c.deletions))
    if report.category is Category.DISTANT_RELATIVE:
        print("  " + tr("protein.report.conserved", count=len(c.conserved), total=len(c.pairs),
                        percent=tr.decimal(c.identity, 1)))
    if c.rmsd is not None:
        meaning = ("rmsd_same" if c.rmsd < 1 else "rmsd_close" if c.rmsd <= 2
                   else "rmsd_different")
        print("  " + tr("protein.report.rmsd", rmsd=tr.decimal(c.rmsd, 2),
                        count=c.superposition.count, meaning=tr(f"protein.report.{meaning}")))
        natural = report.structure.residues()
        worst = sorted((d, j) for j, d in c.deviations.items() if d >= DEVIATION_SHOWN)
        worst = sorted(worst[-MOST_DIFFERENT:], key=lambda item: item[1])
        if worst:
            labels = [f"{AMINO_ACID_CODES.get(natural[j].letter, 'Xaa')}{j + 1} "
                      f"({tr.decimal(d, 1)} Å)" for d, j in worst]
            print("  " + tr("protein.report.most_different", list=", ".join(labels)))
    if c.differences:
        print("  " + tr("protein.report.numbering"))


def save_structures(report: pipeline.ProteinReport):
    """La natural y la tuya (superpuesta sobre la natural), con hidrógenos."""
    saved = []
    if report.structure is not None:
        saved.append(save_with_hydrogens(report.structure,
                                         f"{report.entry.model_id}_DNAinvent.pdb"))
    if report.prediction is not None:
        prediction = report.prediction
        if report.comparison is not None and report.comparison.superposition is not None:
            prediction = moved(prediction, report.comparison.superposition)
        name = f"{report.predictor}_{key_for(report.protein)[:8]}_DNAinvent.pdb"
        saved.append(save_with_hydrogens(prediction, name))
    if len(saved) == 2:
        print(tr("protein.saved_pair"))


def save_with_hydrogens(structure, filename: str):
    from pathlib import Path

    from dnainvent.protein.hydrogens import add_hydrogens
    from dnainvent.protein.pdb import write_pdb

    result = add_hydrogens(structure.residues())
    atoms = [atom for residue in result.residues for atom in residue.atoms.values()]
    path = Path.cwd() / filename
    path.write_text(write_pdb(atoms, structure.title + " + H (DNAinvent)"), encoding="utf-8")
    print(tr("protein.report.atoms", heavy=len(atoms) - result.added, hydrogens=result.added))
    print(tr("protein.saved", path=path))
    return path


# ---------- Base de datos de genes reales ----------

_database = None


def database():
    """La base de datos se abre la primera vez que hace falta y queda abierta."""
    global _database
    if _database is None:
        _database = open_database()
    return _database


class DatabaseProgress:
    """Cada paso en su línea; los que van por lotes (200 de 1.974...) se reescriben en la misma."""

    def __init__(self):
        self.same_line = None

    def __call__(self, key: str, data: dict):
        text = tr(key, **data)
        if "done" in data:
            prefix = "\r" if self.same_line == key else ("\n" if self.same_line else "")
            print(prefix + "  " + text, end="", flush=True)
            self.same_line = key
        else:
            print(("\n" if self.same_line else "") + "  " + text, flush=True)
            self.same_line = None

    def finish(self):
        if self.same_line:
            print()
        self.same_line = None


def significance(value: str | None, colors: bool = True) -> str:
    """Clasificación de ClinVar en el idioma del usuario (y en color, si colors)."""
    if not value:
        return tr("database.significance.none")

    def one(part: str) -> str:
        key = SIGNIFICANCE_KEYS.get(part)
        if key is None:
            return part
        if not colors:
            return tr(f"database.significance.{key}")
        return SIGNIFICANCE_COLORS.get(key, "") + tr(f"database.significance.{key}") + Style.RESET_ALL

    if value in SIGNIFICANCE_KEYS:
        return one(value)
    # ClinVar a veces junta varias: "pathogenic; other", "pathogenic/likely pathogenic/
    # pathogenic, low penetrance". Se traduce cada trozo y se dejan los separadores.
    return "".join(one(part) if i % 2 == 0 else part
                   for i, part in enumerate(re.split(r"(; |/)", value)))


def ask_gene():
    """Pide un símbolo hasta que sea un gen guardado (o se deje vacío). Devuelve la fila o None."""
    if not queries.genes(database()):
        warning(tr("database.empty"))
        return None
    while True:
        symbol = input(tr("prompts.gene_symbol")).strip()
        if not symbol:
            return None
        gene = queries.find_gene(database(), symbol)
        if gene is not None:
            return gene
        warning(tr("database.not_saved", symbol=symbol.upper()))


def db_import():
    symbol = input(tr("prompts.gene_symbol")).strip()
    if not symbol:
        return
    taxon = ask_int(tr("prompts.taxon"), minimum=1, default=HUMAN)
    conn, progress = database(), DatabaseProgress()
    try:
        gene_id = NCBIProvider().import_gene(conn, symbol, taxon, progress)
        gene = conn.execute("SELECT * FROM genes WHERE id = ?", (gene_id,)).fetchone()
        print(Fore.GREEN + tr("database.imported_gene", symbol=gene["symbol"], name=gene["name"])
              + Style.RESET_ALL)
        stats = None
        if taxon != HUMAN:
            print(tr("database.clinvar_human_only"))
        elif confirm("database.clinvar_offer"):
            stats = ClinVarProvider().import_variants(conn, gene["symbol"], progress=progress)
            progress.finish()
            print_clinvar_stats(stats)
        if confirm("database.chembl_offer"):
            import_drugs(conn, gene, progress)
    except DNAinventError as exc:
        progress.finish()
        error(tr.error(exc))
        return
    print(Style.DIM + tr("database.citation") + Style.RESET_ALL)


def import_drugs(conn, gene, progress):
    """Fármacos de ChEMBL: los que actúan sobre la proteína del gen y los indicados para las
    enfermedades que más causan sus variantes."""
    provider = ChEMBLProvider()
    stats = provider.import_gene_drugs(conn, gene["id"], progress)
    diseases = queries.diseases_for_drugs(conn, gene["id"], DISEASES_WITH_DRUGS)
    by_disease = [provider.import_disease_drugs(conn, row["id"], progress) for row in diseases]
    progress.finish()
    print()
    if not stats.accession:
        warning(tr("database.drug_stats.no_protein"))
    drugs = len({d["id"] for d in queries.gene_drugs(conn, gene["id"])}
                | {d["id"] for row in diseases for d in queries.disease_drugs(conn, row["id"])})
    print_labeled([
        ("database.drug_stats.protein", stats.accession or "-"),
        ("database.drug_stats.targets", tr.number(stats.targets)),
        ("database.drug_stats.drugs", tr.number(drugs)),
        ("database.drug_stats.linked", tr.number(stats.indications_linked
                                                 + sum(s.indications_linked for s in by_disease))),
    ], indent="  ")
    print(Style.DIM + tr("database.chembl_citation") + Style.RESET_ALL)


def print_clinvar_stats(stats):
    print()
    print_labeled([
        ("database.stats.found", tr.number(stats.found)),
        ("database.stats.saved", tr("database.stats.saved_value", count=stats.saved,
                                    pathogenic=stats.pathogenic)),
        ("database.stats.with_conditions", tr.number(stats.with_conditions)),
        ("database.stats.not_on_mrna", tr.number(stats.not_on_mrna)),
        ("database.stats.other_gene", tr.number(stats.other_gene)),
        ("database.stats.new_diseases", tr.number(stats.new_diseases)),
    ], indent="  ")
    if stats.saved and stats.with_conditions < stats.saved / 2:
        warning(tr("database.stats.few_conditions", count=stats.with_conditions, saved=stats.saved))
    if stats.condition_batches_failed:
        warning(tr("database.stats.batches_failed", count=stats.condition_batches_failed))
    if stats.unexpected_records:
        warning(tr("database.stats.unexpected", count=stats.unexpected_records))


def db_gene():
    gene = ask_gene()
    if gene is None:
        return
    conn = database()
    strand = {1: "+", -1: "-"}.get(gene["strand"], "?")
    print("\n" + Style.BRIGHT + tr("database.gene.header", symbol=gene["symbol"], name=gene["name"],
                                   organism=gene["scientific_name"]) + Style.RESET_ALL)
    if gene["start_pos"]:
        print("  " + tr("database.gene.location", chromosome=gene["chromosome"],
                        start=gene["start_pos"], end=gene["end_pos"], strand=strand,
                        assembly=gene["assembly"], gene_id=str(gene["ncbi_gene_id"])))

    pending = 0
    for seq in queries.sequences(conn, gene["id"]):
        if not seq["residues"]:
            pending += 1
            continue
        unit = tr("database.units.aa" if seq["mol_type"] == "protein" else "database.units.nt")
        line = tr("database.gene.sequence", accession=f"{seq['accession']}.{seq['version']}",
                  kind=tr(f"database.mol_types.{seq['mol_type']}"), length=seq["length"], unit=unit)
        if seq["cds_start"]:
            line += " · " + tr("database.gene.cds", start=seq["cds_start"], end=seq["cds_end"])
        print("\n  " + Fore.CYAN + line + Style.RESET_ALL)
        start = (seq["cds_start"] or 1) - 1
        print("    " + seq["residues"][start:start + LINE_WIDTH] + "…")
    if pending:
        print("\n  " + tr("database.gene.pending", count=pending))  # nº al final: sin plurales

    counts = queries.significance_counts(conn, gene["id"])
    if not counts:
        print("\n" + tr("database.gene.no_variants"))
        return
    print("\n" + tr("database.gene.variants", count=sum(n for _, n in counts)))
    for value, n in counts:
        print(f"  {tr.number(n):>7}  {significance(value)}")

    rows = queries.diseases(conn, gene["id"], DISEASES_SHOWN)
    if rows:
        print("\n" + tr("database.gene.diseases"))
        for row in rows:
            parts = [tr.count(row[effect], f"variant_{effect}")
                     for effect in ("causal", "protective", "risk_factor") if row[effect]]
            status = queries.disease_status(conn, row["id"])
            note = "" if status == "none" else f" · {status_text(status, short=True)}"
            print(f"  {row['name_en']}: " + ", ".join(parts) + note)
        print(Style.DIM + tr("database.gene.diseases_note") + Style.RESET_ALL)

    drugs = queries.gene_drugs(conn, gene["id"])
    if drugs:
        print("\n" + tr("database.drugs.gene_title"))
        for drug in drugs[:DRUGS_SHOWN]:
            print_drug(drug, drug["max_phase"], drug["mechanism"] or action_text(drug["action"]))
        print(Style.DIM + tr("database.disclaimer") + Style.RESET_ALL)


def choose_variant(gene, conn=None, featured: bool = False):
    """Busca variantes del gen por texto y deja elegir una. Devuelve la fila o None.
    conn: la base de datos del usuario (por defecto) o el catálogo de genes de serie.
    featured: sin texto, enseña las conocidas y mejor revisadas (cards.featured_variants)."""
    conn = conn if conn is not None else database()
    text = input(tr("prompts.variant")).strip()
    if not text and featured:
        found = cards.featured_variants(conn, gene["id"], VARIANTS_SHOWN)
    else:
        found = queries.find_variants(conn, gene["id"], text, causal_only=not text, limit=VARIANTS_SHOWN)
    if not found:
        warning(tr("database.variants.none"))
        return None
    if len(found) == 1:
        return found[0]
    print("\n" + tr("database.variants.found"))
    for number, v in enumerate(found, start=1):
        name = f" «{v['common_name']}»" if v["common_name"] else ""
        print(f"  {number:>2}] {v['hgvs_c']} {v['hgvs_p'] or ''}{name} · {significance(v['clinical_significance'])}")
    if len(found) == VARIANTS_SHOWN:
        print(Style.DIM + tr("database.variants.more", count=VARIANTS_SHOWN) + Style.RESET_ALL)
    return found[ask_int(tr("prompts.choose_variant"), minimum=1, maximum=len(found)) - 1]


def db_compare():
    """La secuencia sana al lado de la variante, codón a codón, y lo que hace en cada enfermedad."""
    gene = ask_gene()
    if gene is None:
        return
    variant = choose_variant(gene)
    if variant is None:
        return
    conn = database()
    accession = f"{variant['accession']}.{variant['version']}"
    print("\n" + Style.BRIGHT + tr("database.compare.title", gene=gene["symbol"],
                                   hgvs_c=variant["hgvs_c"], hgvs_p=variant["hgvs_p"] or "",
                                   accession=accession) + Style.RESET_ALL)
    print("  " + tr("database.compare.global", significance=significance(variant["clinical_significance"])))
    try:
        NCBIProvider().ensure_residues(conn, variant["sequence_id"])
        effect, residues, cds_start = locate(conn, variant["id"])
    except DNAinventError as exc:
        warning(tr.error(exc))
    else:
        show_side_by_side(effect, side_by_side(effect, residues, cds_start))
    show_variant_diseases(variant)


def show_side_by_side(effect, view):
    print("\n  " + tr("database.compare.position", position=effect.position,
                      codon=effect.codon_number, ref=effect.ref_codon, alt=effect.alt_codon))
    labels = [tr("database.compare.codon"), tr("database.compare.healthy"), tr("database.compare.variant")]
    width = max(len(label) for label in labels) + 2
    numbers = "".join(f"{view.first_codon + i:<5}" for i in range(len(view.healthy)))
    print(f"\n  {labels[0]:<{width}}" + Style.DIM + numbers + Style.RESET_ALL)
    for label, codons, protein in ((labels[1], view.healthy, view.healthy_protein),
                                   (labels[2], view.variant, view.variant_protein)):
        line, aas = [], []
        for i, codon in enumerate(codons):
            if i == view.changed_codon:
                b = view.changed_base
                color = Fore.GREEN if codons is view.healthy else Fore.RED
                codon = (Fore.CYAN + codon[:b] + color + Style.BRIGHT + codon[b] + Style.RESET_ALL
                         + Fore.CYAN + codon[b + 1:] + Style.RESET_ALL)
                aa = Style.BRIGHT + three_letter(protein[i]) + Style.RESET_ALL
            else:
                aa = Style.DIM + three_letter(protein[i]) + Style.RESET_ALL
            line.append(codon + "  ")
            aas.append(aa + "  ")
        print(f"  {label:<{width}}" + "".join(line))
        print(f"  {'':<{width}}" + "".join(aas))
    print("\n  " + tr("database.compare.effect", kind=tr(f"database.variant_kinds.{effect.kind}")))
    if effect.kind == "missense" and effect.codon_number > 1:
        old = f"{three_letter(effect.ref_aa)}{effect.codon_number - 1}{three_letter(effect.alt_aa)}"
        print(Style.DIM + "  " + tr("database.compare.old_numbering", old=old) + Style.RESET_ALL)


def show_variant_diseases(variant):
    rows = queries.variant_diseases(database(), variant["id"])
    if not rows:
        print("\n" + tr("database.compare.no_diseases"))
        return
    print("\n" + tr("database.compare.diseases"))
    for row in rows:
        effect = tr(f"database.effects.{row['effect'] or 'none'}")
        print(f"  - {row['name_en']}: {effect} ({significance(row['clinical_significance'])})")


def db_search():
    text = input(tr("prompts.search_text")).strip()
    if not text:
        return
    conn = database()
    rows = queries.search(conn, text)
    if not rows:
        warning(tr("database.search.none"))
        return
    for row in rows:
        if row["kind"] == "gene":
            print("  " + Fore.CYAN + tr("database.search.gene") + Style.RESET_ALL + " " + row["label"])
            continue
        if row["kind"] == "drug":
            drug = conn.execute("SELECT * FROM drugs WHERE id = ?", (row["ref_id"],)).fetchone()
            print("  " + Fore.GREEN + tr("database.search.drug") + Style.RESET_ALL + " "
                  + row["label"].capitalize() + " · " + phase_text(drug["max_phase"], None))
            genes = [g["symbol"] for g in queries.drug_genes(conn, row["ref_id"])]
            if genes:
                print("      " + tr("database.search.drug_genes", list=", ".join(genes)))
            continue
        print("  " + Fore.MAGENTA + tr("database.search.disease") + Style.RESET_ALL + " " + row["label"])
        genes = [f"{g['symbol']} ({tr.count(g['causal'], 'variant_causal')})"
                 for g in queries.genes_for_disease(conn, row["ref_id"])]
        if genes:
            print("      " + tr("database.search.genes", list=", ".join(genes)))


def db_list():
    rows = queries.genes(database())
    if not rows:
        warning(tr("database.empty"))
    for row in rows:
        print(f"  {Fore.CYAN}{row['symbol']:<10}{Style.RESET_ALL} {row['name']} · "
              f"{row['scientific_name']} · {tr.count(row['variant_count'], 'variant')}")
    print(Style.DIM + tr("database.path", path=default_path()) + Style.RESET_ALL)


def phase_text(value, evidence: str | None = "label") -> str:
    """Fase en palabras. Con evidence (de una indicación): una fase 4 que solo viene de
    ensayos no es «aprobado» para esa enfermedad."""
    key = {4: "approved", 3: "phase3", 2: "phase2", 1: "phase1", 0.5: "early"}.get(value, "unknown")
    if key == "approved" and evidence not in ("label", None):
        key = "phase4_trial"
    color = Fore.GREEN if key == "approved" else Fore.YELLOW if key != "unknown" else ""
    return color + tr(f"database.phase.{key}") + Style.RESET_ALL


def action_text(action: str | None) -> str:
    key = ACTION_KEYS.get((action or "").lower())
    return tr(f"database.actions.{key}") if key else (action or "")


def status_text(status: str, short: bool = False) -> str:
    colors = {"approved": Fore.GREEN, "withdrawn": Fore.RED, "trials": Fore.YELLOW, "none": ""}
    group = "status_short" if short else "status"
    return colors[status] + tr(f"database.{group}.{status}") + Style.RESET_ALL


def print_drug(drug, phase, how: str | None, evidence: str | None = "label"):
    """Una línea por fármaco: nombre, fase, retirado, año y cómo actúa."""
    extra = []
    if drug["withdrawn"]:
        extra.append(Fore.RED + tr("database.drugs.withdrawn") + Style.RESET_ALL)
    if drug["first_approval"]:
        extra.append(tr("database.drugs.approved_year", year=str(drug["first_approval"])))
    tail = f" · {' · '.join(extra)}" if extra else ""
    print(f"  {Fore.CYAN}{drug['name'].capitalize()}{Style.RESET_ALL} · {phase_text(phase, evidence)}{tail}")
    if how:
        print(Style.DIM + "      " + how + Style.RESET_ALL)


def db_disease():
    """Una enfermedad: si tiene tratamiento, qué fármacos y cómo actúan, y qué genes la causan."""
    text = input(tr("prompts.disease_text")).strip()
    if not text:
        return
    conn = database()
    found = queries.find_disease(conn, text)
    if not found:
        warning(tr("database.search.none"))
        return
    if len(found) > 1:
        for number, row in enumerate(found[:VARIANTS_SHOWN], start=1):
            print(f"  {number:>2}] {row['name_en']} · {tr.count(row['variants'], 'variant')}")
        found = [found[ask_int(tr("prompts.choose_disease"), minimum=1,
                               maximum=min(len(found), VARIANTS_SHOWN)) - 1]]
    disease = found[0]
    if not queries.disease_drugs(conn, disease["id"]) and confirm("database.disease.search_drugs"):
        progress = DatabaseProgress()
        try:
            ChEMBLProvider().import_disease_drugs(conn, disease["id"], progress)
        except DNAinventError as exc:
            progress.finish()
            error(tr.error(exc))
        progress.finish()

    print("\n" + Style.BRIGHT + disease["name_en"] + Style.RESET_ALL
          + (f"  ({disease['mondo_id']})" if disease["mondo_id"] else ""))
    print("  " + status_text(queries.disease_status(conn, disease["id"])))
    genes = [f"{g['symbol']} ({tr.count(g['causal'], 'variant_causal')})"
             for g in queries.genes_for_disease(conn, disease["id"]) if g["causal"]]
    if genes:
        print("  " + tr("database.search.genes", list=", ".join(genes)))
    drugs = queries.disease_drugs(conn, disease["id"])
    if drugs:
        print("\n" + tr("database.disease.drugs"))
        for drug in drugs[:DRUGS_SHOWN]:
            print_drug(drug, drug["phase_for_disease"], drug["mechanisms"], drug["evidence"])
        if len(drugs) > DRUGS_SHOWN:
            print(Style.DIM + tr("database.disease.more_drugs", count=len(drugs) - DRUGS_SHOWN) + Style.RESET_ALL)
    print(Style.DIM + tr("database.disclaimer") + Style.RESET_ALL)


def db_pocket():
    """Un fármaco dentro de su proteína: qué aminoácidos lo rodean y cómo lo sujetan."""
    pdb_id = input(tr("prompts.pdb_id")).strip()
    if pdb_id:
        show_pocket(pdb_id, database())


def show_pocket(pdb_id: str, conn, highlight: str | None = None, label: str | None = None):
    """highlight: código del fármaco dentro de la estructura (5L7), que se señala con su nombre."""
    try:
        structure = RCSB().structure(pdb_id)
    except DNAinventError as exc:
        error(tr.error(exc))
        return
    names = {r["uniprot_id"]: r["symbol"] for r in
             conn.execute("SELECT uniprot_id, symbol FROM genes WHERE uniprot_id IS NOT NULL")}
    print("\n" + Style.BRIGHT + f"{pdb_id.upper()}: {structure.title.capitalize()}" + Style.RESET_ALL)
    chains = [f"{chain} = {acc}" + (f" ({names[acc]})" if acc in names else "")
              for chain, acc in structure.chain_accessions.items()]
    if chains:
        print("  " + tr("database.pocket.chains", list=", ".join(chains)))

    found = ligand_tools.find_ligands(structure)
    if not found:
        warning(tr("database.pocket.no_ligands"))
        return
    print("\n" + tr("database.pocket.ligands"))
    for number, lig in enumerate(found, start=1):
        mark = (Fore.GREEN + f"  ← {label}" + Style.RESET_ALL) if highlight and lig.code == highlight and label else ""
        print(f"  {number:>2}] {lig.code} ({tr('database.pocket.chain')} {lig.chain}{lig.resi}) · "
              f"{tr(f'database.ligand_kinds.{lig.kind}')} · {tr.count(len(lig.heavy_atoms), 'atom')}{mark}")
    ligand = found[ask_int(tr("prompts.choose_ligand"), minimum=1, maximum=len(found)) - 1]

    pocket = ligand_tools.pocket(structure, ligand)
    print("\n" + tr("database.pocket.residues", code=ligand.code, count=len(pocket)))
    colors = {"covalent": Fore.MAGENTA, "hbond": Fore.CYAN, "hydrophobic": Fore.YELLOW, "contact": ""}
    for residue in pocket[:POCKET_SHOWN]:
        kind = colors[residue.kind] + tr(f"database.contact_kinds.{residue.kind}") + Style.RESET_ALL
        print(f"  {residue.resn.capitalize()}{residue.resi} ({residue.chain}) · {kind} · "
              f"{tr.decimal(residue.distance, 1)} Å")
    if any(r.kind == "covalent" for r in pocket):
        print("\n  " + tr("database.pocket.covalent_note"))
    print(Style.DIM + tr("database.pocket.note") + Style.RESET_ALL)


# ---------- Genes de serie: las fichas ----------
# Leen el catálogo (~/.dnainvent/catalog.db, solo lectura). Los datos salen de
# dnainvent.database.cards, que también usará la web: aquí solo se pintan.

_catalog = None
CARD_COLORS = {"pathogenic": Fore.RED, "uncertain": Fore.YELLOW, "benign": Fore.GREEN,
               "special": Fore.MAGENTA, "unclassified": Style.DIM}
CARD_WIDTH = 64
ONSET_KEYS = {"antenatal": "antenatal", "neonatal": "neonatal", "infancy": "infancy",
              "childhood": "childhood", "adolescent": "adolescent", "adult": "adult",
              "elderly": "elderly", "all ages": "all_ages"}
FREQUENCY_STUDIES = (("gnomad", "gnomAD"), ("1000 genomes", "1000 Genomes"), ("topmed", "TOPMed"),
                     ("exac", "ExAC"), ("go-esp", "GO-ESP"))


def catalog():
    """El catálogo de genes de serie, abierto la primera vez que hace falta (None si no está)."""
    global _catalog
    if _catalog is None:
        try:
            _catalog = open_catalog()
        except CatalogTooOld:
            warning(tr("cards.catalog_old"))
            return None
        if _catalog is None:
            warning(tr("cards.catalog_missing", path=catalog_path()))
    return _catalog


def card_header(title: str, right: str = ""):
    print("\n " + "═" * CARD_WIDTH)
    gap = max(1, CARD_WIDTH - 2 - len(title) - len(right))
    print("  " + Style.BRIGHT + title + Style.RESET_ALL + " " * gap + right)
    print(" " + "═" * CARD_WIDTH)


def card_footer(sources_key: str, **params):
    print(" " + "─" * CARD_WIDTH)
    print(Style.DIM + "  " + tr("database.disclaimer") + "\n  " + tr(sources_key, **params) + Style.RESET_ALL)


def colored(color_key: str, text: str) -> str:
    return CARD_COLORS[color_key] + "●" + Style.RESET_ALL + " " + text


def disease_label(name: dict) -> str:
    """El nombre en el idioma del usuario; si no está traducido, el inglés con la marca."""
    if tr.language == "en":
        return name.get("label_en") or name["en"]
    own = name.get(tr.language)
    if own:
        return own
    mark = tr("cards.english_name")
    return f"{name['en']} {Style.DIM}{mark}{Style.RESET_ALL}" if mark else name["en"]


def drug_label(name: str, chembl_id: str | None = None) -> str:
    """El nombre escrito a mano en el idioma del usuario (texts/*.json) o el de ChEMBL."""
    own = texts.drug(chembl_id, tr.language)
    return own["name"] if own else name.capitalize()


def gene_label(symbol: str, ncbi_name: str | None) -> str:
    own = texts.gene(symbol, tr.language)
    return own["name"] if own else (ncbi_name or "")


def paragraph(text: str, indent: str = "  ") -> str:
    return textwrap.fill(text, width=CARD_WIDTH, initial_indent=indent, subsequent_indent=indent)


def print_links(links: list[tuple[str, str]]):
    """Las páginas de las fuentes de la ficha (cards.*_links)."""
    if links:
        print(Style.DIM + "  " + tr("cards.links.title") + "\n"
              + "\n".join(f"   {name}: {url}" for name, url in links) + Style.RESET_ALL)


def print_text_sources(section: str, key: str):
    urls = texts.sources(section, key)
    if urls:
        print(Style.DIM + "  " + tr("cards.text_sources") + "\n" + "\n".join(f"   {u}" for u in urls)
              + Style.RESET_ALL)


def thousands(number_text: str) -> str:
    """'10 000' (Orphanet) -> '10.000' en castellano y catalán, '10,000' en inglés."""
    sep = "." if tr.decimal_separator == "," else ","
    return number_text.strip().replace(" ", sep)


def prevalence_text(p: dict | None) -> str | None:
    if not p or "/" not in p["class"]:
        return None
    left, right = (part.strip() for part in p["class"].split("/", 1))
    place = p["place"]
    place_text = (tr(f"cards.place.{place}") if place in ("worldwide", "europe")
                  else tr("cards.place.other", place=place) if place else "")
    return tr("cards.prevalence", range=left, per=thousands(right),
              who=tr(f"cards.who.{p['type']}"), place=place_text)


def inheritance_text(keys: list[str], explain: bool = False) -> str:
    parts = []
    for key in keys:
        text = tr(f"cards.inheritance.{key}")
        if text == f"cards.inheritance.{key}":
            text = key                                  # un tipo que aún no está traducido
        help_key = f"cards.inheritance_help.{key}"
        if explain and tr(help_key) != help_key:
            text += f" ({tr(help_key)})"
        parts.append(text)
    return ", ".join(parts)


def withdrawal_text(w: dict | None) -> str:
    if not w:
        return ""
    if w["scope"] == "worldwide":
        text = tr("cards.withdrawn.worldwide", year=str(w["year"]))
    elif w.get("where") == "eu":
        text = tr("cards.withdrawn.eu", year=str(w["year"]))
    elif w.get("year"):
        text = tr("cards.withdrawn.some_year", year=str(w["year"]))
    else:
        text = tr("cards.withdrawn.some")
    return Fore.RED + text + Style.RESET_ALL


def review_bar(percent: int, key: str) -> str:
    filled = percent // 5
    return (f"{tr('cards.review'):<20}" + "█" * filled + Style.DIM + "░" * (20 - filled) + Style.RESET_ALL
            + f"  {percent} %\n  {'':<20}" + tr(f"cards.review_levels.{key}"))


def frequency_study(card: dict) -> str:
    """'The Genome Aggregation Database (gnomAD), exomes' -> 'gnomAD'"""
    low = (card["frequency_source"] or "").lower()
    return next((name for word, name in FREQUENCY_STUDIES if word in low), card["frequency_source"] or "gnomAD")


def frequency_text(card: dict) -> str:
    f = card["frequency"]
    if not f:
        return tr("cards.no_frequency")
    source = frequency_study(card)
    if f["value"] >= 0.1:
        return tr("cards.frequency_percent", percent=tr.decimal(f["value"] * 100, 1, trim=True), source=source)
    return tr("cards.frequency", n=tr.number(f["one_in"]), source=source)


def molecule_text(molecule_type: str | None) -> str:
    key = (molecule_type or "unknown").lower().replace(" ", "_")
    text = tr(f"cards.molecule.{key}")
    return molecule_type or "" if text == f"cards.molecule.{key}" else text


def card_choice(options: list[tuple[str, str]]) -> str:
    """Pinta [1] Opción  [2] Otra  [0] Volver y devuelve la tecla elegida ('0' = volver)."""
    print("\n  " + "  ".join(f"[{k}] {label}" for k, label in options) + f"  [0] {tr('menu.back')}")
    keys = {k for k, _ in options}
    while True:
        choice = input(tr("common.choose_option")).strip()
        if choice in keys or choice in ("0", ""):
            return choice or "0"
        print(tr("common.invalid_option"))


def pick(items: list, prompt_key: str):
    """Pide un número de la lista; None si se deja vacío."""
    if not items:
        return None
    while True:
        text = input(tr(prompt_key)).strip()
        if text in ("", "0"):
            return None
        if text.isdigit() and 1 <= int(text) <= len(items):
            return items[int(text) - 1]
        print(tr("common.invalid_option"))


def db_catalog():
    """Los 16 genes de serie; desde cada gen se llega a sus variantes, enfermedades y fármacos."""
    conn = catalog()
    if conn is None:
        return
    while True:
        genes = queries.genes(conn)
        print("\n        " + tr("cards.title"))
        for number, gene in enumerate(genes, start=1):
            print(f"    {number:>2}] {Fore.CYAN}{gene['symbol']:<6}{Style.RESET_ALL} "
                  f"{gene_label(gene['symbol'], gene['name'])} · "
                  + tr.count(gene["variant_count"], "variant"))
        gene = pick(genes, "cards.choose_gene")
        if gene is None:
            return
        show_gene_card(gene["id"])


def show_gene_card(gene_id: int):
    conn = catalog()
    card = cards.gene_card(conn, gene_id)
    own = texts.gene(card["symbol"], tr.language)
    card_header(f"{card['symbol']} · {gene_label(card['symbol'], card['name'])}",
                tr("cards.chromosome", chromosome=card["chromosome"] or "?"))
    if own and own.get("summary"):
        print("\n" + paragraph(own["summary"]))
    print("\n  " + tr("cards.known", total=tr.number(card["total"])))
    for key in cards.COLORS:
        if card["colors"][key]:
            print("   " + colored(key, f"{tr(f'cards.colors.{key}'):<44}{tr.number(card['colors'][key]):>7}"))
    if card["known_variants"]:
        names = ", ".join(dict.fromkeys(v["common_name"] for v in card["known_variants"]))
        print("\n  " + tr("cards.named", list=names))
    if own and own.get("special"):
        print("\n  " + Style.BRIGHT + tr("cards.special") + Style.RESET_ALL)
        print(paragraph(own["special"]))
    print("\n  " + Style.BRIGHT + tr("cards.main_diseases") + Style.RESET_ALL)
    if not card["diseases"]:
        nota = (own or {}).get("diseases_note")
        print(paragraph(nota) if nota else "   " + tr("cards.no_diseases"))
    for number, d in enumerate(card["diseases"], start=1):
        extra = [inheritance_text(d["inheritance"])] if d["inheritance"] else []
        if prevalence_text(d["prevalence"]):
            extra.append(prevalence_text(d["prevalence"]))
        tail = (Style.DIM + "  · " + " · ".join(extra) + Style.RESET_ALL) if extra else ""
        print(f"   {number}. {disease_label(d['name'])}{tail}")
    if own and own.get("did_you_know"):
        print("\n  " + Style.BRIGHT + tr("cards.did_you_know") + Style.RESET_ALL)
        for fact in own["did_you_know"]:
            print(textwrap.fill(fact, width=CARD_WIDTH, initial_indent="   · ", subsequent_indent="     "))
    card_footer("cards.sources.gene")
    print_text_sources("genes", card["symbol"])
    print_links(cards.gene_links(card))

    options = [("1", tr("cards.menu.variants")), ("2", tr("cards.menu.diseases")), ("3", tr("cards.menu.drugs"))]
    if cancer_cells.role_of(card["symbol"]):
        options.append(("4", tr("cards.menu.cancer_cells")))
    while True:
        choice = card_choice(options)
        if choice == "0":
            return
        if choice == "4":
            print_cancer_cells()
        elif choice == "1":
            variant = choose_variant({"id": card["id"]}, conn, featured=True)
            if variant is not None:
                show_variant_card(variant["id"])
        elif choice == "2":
            for number, d in enumerate(card["diseases"], start=1):
                print(f"   {number}] {disease_label(d['name'])}")
            disease = pick(card["diseases"], "cards.choose_disease")
            if disease is not None:
                show_disease_card(disease["id"])
        else:
            drugs = queries.gene_drugs(conn, card["id"])
            if not drugs:
                print("\n  " + tr("cards.no_gene_drugs"))
                continue
            print("\n  " + tr("cards.gene_drugs", symbol=card["symbol"]))
            for number, drug in enumerate(drugs[:DRUGS_SHOWN], start=1):
                print(f"   {number:>2}] {drug_label(drug['name'], drug['chembl_id'])} · {phase_text(drug['max_phase'])}"
                      + (" · " + withdrawal_text(cards.withdrawal(drug)) if cards.withdrawal(drug) else ""))
            drug = pick(drugs[:DRUGS_SHOWN], "cards.choose_drug")
            if drug is not None:
                show_drug_card(drug["id"])


def ai_scorer_name(scorer: str) -> str:
    """Nombre en castellano del puntuador. Si el Atlas añade uno que no conocemos, su nombre tal
    cual, que es mejor que enseñar el código de la clave."""
    key = f"cards.ai.scorers.{scorer}"
    name = tr(key)
    return scorer if name == key else name


def ai_score_line(score: dict) -> str:
    """«Cantidad de ARN · 0,03 · cuantil 1,00 · sangre (CL:0000187)»."""
    parts = [ai_scorer_name(score["scorer"])]
    if score["score"] is not None:
        parts.append(tr.decimal(score["score"], 3, trim=True))
    if score["quantile"] is not None:
        parts.append(tr("cards.ai.quantile_line", value=tr.decimal(score["quantile"], 2)))
    if score["track"]:
        parts.append(score["track"])
    if score["gene"]:                          # puede ser un gen vecino, no el de la ficha
        parts.append(f"{tr('cards.ai.gene')}: {score['gene']}")
    return " · ".join(parts)


def print_ai_scores(families: list[dict], every_one: bool = False):
    """Las predicciones de AlphaGenome por familias (#52). De serie, solo la más destacada de cada
    familia; con every_one, los 22 puntuadores. Nunca sin el aviso: es un modelo, no una medida."""
    if not families:
        return                                 # el catálogo no trae predicciones: no se enseña nada
    print("\n  " + Style.BRIGHT + tr("cards.ai.title") + Style.RESET_ALL)
    print(paragraph(tr("cards.ai.intro"), indent="   "))
    for group in families:
        name = tr(f"cards.ai.families.{group['family']}")
        print("\n   " + Style.BRIGHT + name + Style.RESET_ALL)
        print(Style.DIM + paragraph(tr(f"cards.ai.family_help.{group['family']}"), indent="   ")
              + Style.RESET_ALL)
        for score in (group["scores"] if every_one else [group["top"]]):
            print("    " + ai_score_line(score))
    print(Style.DIM + "\n" + paragraph(tr("cards.ai.notice")))
    print(paragraph(tr("cards.ai.citation")) + Style.RESET_ALL)


def show_variant_card(variant_id: int):
    conn = catalog()
    card = cards.variant_card(conn, variant_id)
    title = (f"{card['common_name']} · " if card["common_name"] else "") + \
        f"{card['gene']} {card['hgvs_c']} {card['hgvs_p'] or ''}".strip()
    card_header(title)
    story = texts.variant(card["gene"], card["hgvs_c"], tr.language)
    if story:
        print("\n" + paragraph(story))
    print("\n  " + colored(card["color"], tr(f"cards.color_one.{card['color']}"))
          + "   " + Style.DIM + tr("cards.clinvar_says", significance=card["significance"] or "-") + Style.RESET_ALL)
    print("  " + review_bar(card["review"], card["review_key"]))

    change = card["change"]
    print("\n  " + Style.BRIGHT + tr("cards.change") + Style.RESET_ALL)
    if change:
        e = change["effect"]
        for label, codon, aa in ((tr("cards.healthy"), e.ref_codon, e.ref_aa), (tr("cards.mutated"), e.alt_codon, e.alt_aa)):
            print("   " + tr("cards.codon_line", label=f"{label:<16}", codon=codon, amino=tr.amino_acid(aa)))
        print("   " + Style.DIM + tr(f"database.variant_kinds.{e.kind}") + Style.RESET_ALL)
    else:
        print("   " + tr("cards.no_change"))
    print("\n  " + frequency_text(card))

    print("\n  " + Style.BRIGHT + tr("cards.per_disease") + Style.RESET_ALL)
    if not card["diseases"]:
        print("   " + tr("cards.no_variant_diseases"))
    for d in card["diseases"]:
        # Si ClinVar no la da como causa, factor de riesgo o protección, se dice lo que ClinVar
        # dice de ella («benigna», «respuesta a un fármaco»…), no «sin efecto claro»
        effect = tr(f"database.effects.{d['effect']}") if d["effect"] else \
            significance(d["significance"], colors=False)
        print("   " + colored(d["color"], f"{disease_label(d['name'])} · {effect}") + Style.DIM
              + f"  {d['review']} %" + Style.RESET_ALL)
    if card["other_diseases"]:
        print(Style.DIM + "   " + tr("cards.other_diseases", more=tr.count(card["other_diseases"], "more_disease"))
              + Style.RESET_ALL)
    print(Style.DIM + "\n  " + tr("cards.review_note") + Style.RESET_ALL)
    families = cards.ai_scores_by_family(card["ai_scores"])
    print_ai_scores(families)
    if card["frequency"]:
        card_footer("cards.sources.variant", source=frequency_study(card))
    else:
        card_footer("cards.sources.variant_no_frequency")
    print_text_sources("variants", f"{card['gene']}:{card['hgvs_c']}")
    print_links(cards.variant_links(card))

    in_3d = protein3d.variant_change(conn, card["id"]) is not None
    while True:
        options = [("1", tr("cards.menu.technical"))]
        if card["diseases"]:
            options.append(("2", tr("cards.menu.diseases")))
        if in_3d:
            options.append(("3", tr("cards.protein3d.menu")))
        if families:
            options.append(("4", tr("cards.ai.menu")))
        choice = card_choice(options)
        if choice == "0":
            return
        if choice == "1":
            show_variant_technical(card)
        elif choice == "3":
            show_variant_3d(card)
        elif choice == "4":
            print_ai_scores(families, every_one=True)
        else:
            for number, d in enumerate(card["diseases"], start=1):
                print(f"   {number}] {disease_label(d['name'])}")
            disease = pick(card["diseases"], "cards.choose_disease")
            if disease is not None:
                show_disease_card(disease["id"])


def residue_name(letter: str, number: int) -> str:
    return f"{AMINO_ACID_CODES.get(letter, 'Xaa')}{number}"


def show_variant_3d(card: dict, afdb=None):
    """El aminoácido de la variante en la estructura de AlphaFold de la proteína sana: dónde
    está, qué cambia y, si se quiere, el microscopio 3D con el sitio marcado."""
    conn = catalog()
    print("\n  " + Style.DIM + tr("cards.protein3d.loading") + Style.RESET_ALL)
    site = protein3d.variant_site(conn, card["id"], afdb if afdb is not None else AlphaFoldDB())
    print("\n  " + Style.BRIGHT + tr("cards.protein3d.title", label=site.get("label", "")) + Style.RESET_ALL)
    if not site["available"]:
        reason = site["reason"]
        params = {"length": tr.number(site.get("length", 0))} if reason == "too_long" else {}
        if reason == "service":
            params = {"error": tr.error(site["error"])}
        print(paragraph(tr(f"cards.protein3d.reasons.{reason}", **params)))
        return
    print("   " + tr("cards.protein3d.model", model=f"{site['model_id']}-v{site['version']}"))
    print("   " + tr("cards.protein3d.position", number=site["number"], length=tr.number(site["length"])))
    print("   " + tr(f"cards.protein3d.burial.{site['burial']}", neighbors=site["neighbors"]))
    if site["plddt"] is not None:
        print("   " + tr("cards.protein3d.confidence", band=tr(f"protein.confidence.{site['confidence']}"),
                         value=tr.decimal(site["plddt"], 0)))
    if site["contacts"]:
        print("   " + tr("cards.protein3d.contacts",
                         list=", ".join(residue_name(c["residue"], c["number"]) for c in site["contacts"])))
    if site["changes"]:
        print("\n  " + tr("cards.protein3d.what_changes"))
        for key in site["changes"]:
            print("   · " + tr(f"cards.protein3d.changes.{key}"))
    meaning = [tr(f"cards.protein3d.meaning.{key}", **params) for key, params in site_meanings(site)]
    if meaning:
        print("\n" + paragraph(" ".join(meaning)))
    print("\n" + Style.DIM + paragraph(tr("cards.protein3d.note")) + Style.RESET_ALL)
    print(Style.DIM + "  " + tr("cards.protein3d.sources") + Style.RESET_ALL)

    if card_choice([("1", tr("cards.protein3d.open"))]) == "1":
        open_site_in_microscope(site)


def site_meanings(site: dict) -> list[tuple[str, dict]]:
    """Qué significa el cambio en ese sitio (claves de cards.protein3d.meaning)."""
    out, changes = [], set(site["changes"])
    charge = {"loses_negative", "loses_positive", "gains_negative", "gains_positive", "charge_reversed"}
    if site["kind"] in ("nonsense", "frameshift"):
        params = {"lost": tr.number(site["lost"])}
        if site["kind"] == "nonsense":
            params["percent"] = tr.decimal(site["lost"] / site["length"] * 100, 0)
        out.append((site["kind"], params))
    elif site["kind"] in ("deletion", "insertion"):
        out.append((site["kind"], {}))
    if site["burial"] == "disordered":
        out.append(("disordered", {}))
    elif site["burial"] == "exposed":
        if "polar_to_hydrophobic" in changes:
            out.append(("surface_sticky", {}))
        elif changes & charge:
            out.append(("surface_charge", {}))
    elif site["burial"] == "buried" and changes & (charge | {"hydrophobic_to_polar", "bigger", "to_proline"}):
        out.append(("buried", {}))
    for key in ("to_proline", "from_glycine", "cysteine"):
        if key in changes:
            out.append((key, {}))
    return out


def open_site_in_microscope(site: dict):
    from dnainvent.protein.session import Panel, write_session
    missing = launcher.missing_dependencies()
    if missing:
        error(tr("microscope.missing", packages=missing))
        print(tr("microscope.install"))
        return
    label = f"{site['gene']} · {site['uniprot']} · AlphaFold"
    panel = Panel(site["structure"], label, {site["index"]: site["label"]}, site["start"], site["count"])
    session = write_session([panel])
    print(tr("protein.microscope.window", first=site["start"] + 1, last=site["start"] + site["count"],
             length=site["length"]))
    launcher.open_protein_microscope(session, tr.language)
    print(tr("microscope.opening"))


def show_variant_technical(card: dict):
    conn = catalog()
    print("\n  " + Style.BRIGHT + tr("cards.technical.title") + Style.RESET_ALL)
    print("   " + tr("cards.technical.hgvs", accession=card["accession"], hgvs_c=card["hgvs_c"],
                     hgvs_p=card["hgvs_p"] or ""))
    if card["dbsnp"]:
        print("   " + tr("cards.technical.dbsnp", rs=card["dbsnp"]))
    if card["clinvar_id"]:
        print("   " + tr("cards.technical.clinvar", id=f"VCV{card['clinvar_id']:09d}"))
    review = conn.execute("SELECT review_status FROM variants WHERE id = ?", (card["id"],)).fetchone()[0]
    print("   " + tr("cards.technical.review", status=review or "-"))
    rows = conn.execute(
        """SELECT vd.rcv_accession, vd.clinical_significance, vd.review_status, d.name_en,
                  (SELECT COUNT(DISTINCT x.disease_id) FROM variant_diseases x
                   WHERE x.rcv_accession = vd.rcv_accession) AS diseases
           FROM variant_diseases vd JOIN diseases d ON d.id = vd.disease_id
           WHERE vd.variant_id = ? ORDER BY vd.rcv_accession, d.name_en""", (card["id"],)).fetchall()
    if rows:
        print("   " + tr("cards.technical.records"))
        for r in rows:
            many = tr("cards.technical.many") if r["diseases"] > 1 else ""
            print(Style.DIM + "    " + tr("cards.technical.record", rcv=r["rcv_accession"] or "-",
                                          disease=r["name_en"], significance=r["clinical_significance"] or "-",
                                          review=cards.review_level(r["review_status"])[0], many=many)
                  + Style.RESET_ALL)


def show_disease_card(disease_id: int):
    conn = catalog()
    card = cards.disease_card(conn, disease_id)
    while True:
        listed = draw_disease_card(card)
        drug = pick(listed, "cards.choose_drug") if listed else None
        if drug is None:
            return
        show_drug_card(drug["id"])


def draw_disease_card(card: dict) -> list:
    """Pinta la ficha y devuelve los fármacos numerados, en el orden en que salen."""
    name = disease_label(card["name"])
    right = f"({card['name']['en']})" if card["name"].get(tr.language) and tr.language != "en" else ""
    card_header(name, right)
    if card["genes"]:
        print("\n  " + tr("cards.genes", list=", ".join(g["symbol"] for g in card["genes"])))
    if card["inheritance"]:
        print("  " + tr("cards.inheritance_line", list=inheritance_text(card["inheritance"], explain=True)))
    if card["onset"]:
        onset = [tr(f"cards.onset.{ONSET_KEYS[o.lower()]}") if o.lower() in ONSET_KEYS else o for o in card["onset"]]
        print("  " + tr("cards.onset_line", list=", ".join(onset)))
    if prevalence_text(card["prevalence"]):
        print("  " + tr("cards.prevalence_line", text=prevalence_text(card["prevalence"])))

    note = texts.disease_note(card["name"]["en"], tr.language)
    # Si hay una nota escrita a mano y ningún fármaco, no se dice «puede que estén con otro nombre»
    status = "none_known" if note and card["status"] == "none" else card["status"]
    print("\n  " + Style.BRIGHT + tr(f"cards.treatment.{status}") + Style.RESET_ALL)
    if card["status"] in ("approved", "withdrawn"):
        print("  " + Style.DIM + tr("cards.approved_note") + Style.RESET_ALL)
    if note:
        print(paragraph(note))
    listed = []
    for group, key in (("approved_cause", "cards.cause"), ("approved_symptoms", "cards.symptoms")):
        if not card[group]:
            continue
        print("\n  " + tr(key))
        for drug in card[group]:
            listed.append(drug)
            year = f" ({drug['first_approval']})" if drug["first_approval"] else ""
            print(f"   {len(listed):>2}] {Fore.CYAN}{drug_label(drug['name'], drug['chembl_id'])}{Style.RESET_ALL}{year}"
                  + Style.DIM + f" · {molecule_text(drug['molecule_type'])}" + Style.RESET_ALL
                  + (f"  {withdrawal_text(drug['withdrawal'])}" if drug["withdrawal"] else ""))
            if drug["registered_as"]:
                print("       " + Style.DIM + tr("cards.registered_as", disease=disease_label(drug["registered_as"]))
                      + Style.RESET_ALL)
    if card["trials"]:
        print("\n  " + tr("cards.trials", count=len(card["trials"])) + Style.DIM + "  "
              + ", ".join(drug_label(d["name"], d["chembl_id"]) for d in card["trials"][:8])
              + ("…" if len(card["trials"]) > 8 else "") + Style.RESET_ALL)
    card_footer("cards.sources.disease")
    if note:
        print_text_sources("disease_notes", card["name"]["en"])
    print_links(cards.disease_links(card))
    return listed


def show_drug_card(drug_id: int):
    conn = catalog()
    card = cards.drug_card(conn, drug_id)
    label = drug_label(card["name"], card["chembl_id"])
    card_header(label, molecule_text(card["molecule_type"]))
    if card["withdrawal"]:
        print("\n  " + withdrawal_text(card["withdrawal"]))
    if card["first_approval"]:
        print(("\n  " if not card["withdrawal"] else "  ") + tr("cards.approved_year", year=str(card["first_approval"])))

    own = texts.drug(card["chembl_id"], tr.language)
    if own and own.get("why"):
        print("\n  " + Style.BRIGHT + tr("cards.why") + Style.RESET_ALL)
        print(paragraph(own["why"]))

    print()
    if card["genes"]:
        key = "cards.acts_on_complex_gene" if card["complex"] else "cards.acts_on_gene"
        print("  " + tr(key, list=", ".join(g["symbol"] for g in card["genes"])))
    if card["mechanisms"]:
        for m in card["mechanisms"]:
            print("  " + tr("cards.acts_on", target=m["target_name"] or "?", action=action_text(m["action"])))
    else:
        print("  " + tr("cards.no_mechanism"))

    if card["diseases"]:
        print("\n  " + tr("cards.for_diseases") + ":")
        for d in card["diseases"][:DRUGS_SHOWN]:
            state = "" if d["approved"] else Style.DIM + f" ({tr('cards.in_trials')})" + Style.RESET_ALL
            print(f"   · {disease_label(d['name'])}{state}")
    card_footer("cards.sources.drug")
    print_text_sources("drugs", card["chembl_id"] or "")
    print_links(cards.drug_links(card))

    while True:
        options = [("1", tr("cards.menu.structure", pdb=card["structure"]))] if card["structure"] else []
        if card["diseases"]:
            options.append(("2", tr("cards.menu.diseases")))
        if not options:
            return
        choice = card_choice(options)
        if choice == "0":
            return
        if choice == "1":
            show_pocket(card["structure"], conn, highlight=card["ligand"], label=label)
        else:
            shown = card["diseases"][:DRUGS_SHOWN]
            for number, d in enumerate(shown, start=1):
                print(f"   {number}] {disease_label(d['name'])}")
            disease = pick(shown, "cards.choose_disease")
            if disease is not None:
                show_disease_card(disease["id"])


def print_chromosome(chromosome: dict, group: str):
    """La ficha de un cromosoma: grupo, tamaño, forma, su nota si la tiene y sus genes de serie."""
    name = chromosome["name"]
    print("\n  " + Style.BRIGHT + tr("karyotype.chromosome", name=name) + Style.RESET_ALL
          + " · " + tr("karyotype.group", group=group)
          + " · " + tr("karyotype.length", millions=tr.decimal(chromosome["length"] / 1e6, 1, trim=True)))
    print(paragraph(tr(f"karyotype.shapes.{chromosome['shape']}")))
    if chromosome["has_note"]:
        print(paragraph(tr(f"karyotype.notes.{name}")))
    if not chromosome["genes"]:
        print(paragraph(tr("karyotype.no_genes")))
        return
    print("\n  " + tr("karyotype.genes") + ":")
    for number, gene in enumerate(chromosome["genes"], start=1):
        print(f"   {number}] {Fore.CYAN}{gene['symbol']:<6}{Style.RESET_ALL} "
              f"{gene_label(gene['symbol'], gene['name'])} · {gene['band'] or name}")


def db_karyotype():
    """El cariotipo (#66): los 7 grupos con sus cromosomas y, desde cada uno, sus genes de serie."""
    groups = karyotype.overview(catalog())        # sin catálogo también se enseña, pero sin genes
    found = {c["name"]: (c, g["group"]) for g in groups for c in g["chromosomes"]}
    while True:
        print("\n        " + tr("karyotype.title"))
        print(paragraph(tr("karyotype.intro")))
        for g in groups:
            print("\n  " + Style.BRIGHT + tr("karyotype.group", group=g["group"]) + Style.RESET_ALL)
            print(Style.DIM + paragraph(tr(f"karyotype.groups.{g['group']}")) + Style.RESET_ALL)
            for c in g["chromosomes"]:
                symbols = ", ".join(gene["symbol"] for gene in c["genes"])
                print(f"    {c['name']:>2}  {Fore.CYAN}{symbols}{Style.RESET_ALL}")
        print(Style.DIM + "\n" + paragraph(tr("karyotype.source")) + Style.RESET_ALL)
        name = input(tr("karyotype.choose")).strip().upper()
        if name in ("", "0"):
            return
        if name not in found:
            print(tr("common.invalid_option"))
            continue
        chromosome, group = found[name]
        print_chromosome(chromosome, group)
        gene = pick(chromosome["genes"], "karyotype.choose_gene")
        if gene is not None:
            show_gene_card(gene["id"])


def print_cancer_cells():
    """«Cómo una célula se vuelve cancerosa» (#68), con sus fuentes y el aviso de siempre."""
    print("\n  " + Style.BRIGHT + tr("cancer_cells.title") + Style.RESET_ALL)
    print(paragraph(tr("cancer_cells.intro")))
    for section in cancer_cells.SECTIONS:
        print("\n  " + Style.BRIGHT + tr(f"cancer_cells.sections.{section}.title") + Style.RESET_ALL)
        print(paragraph(tr(f"cancer_cells.sections.{section}.text")))
        if section == "genes":
            for role, symbols in cancer_cells.ROLES.items():
                print("\n   " + tr(f"cancer_cells.roles.{role}.title")
                      + f" · {Fore.CYAN}{', '.join(symbols)}{Style.RESET_ALL}")
                print(paragraph(tr(f"cancer_cells.roles.{role}.text"), indent="   "))
    print(Style.DIM + "\n" + paragraph(tr("database.disclaimer")) + "\n" + paragraph(tr("cancer_cells.source"))
          + "\n" + "\n".join(f"   {url}" for url in cancer_cells.SOURCES) + Style.RESET_ALL)


def db_cancer_cells():
    """El texto y, desde él, las fichas de los genes que salen de ejemplo."""
    conn = catalog()                              # sin catálogo también se lee, pero sin fichas
    series = {g["symbol"]: g for g in queries.genes(conn)} if conn is not None else {}
    genes = [series[s] for symbols in cancer_cells.ROLES.values() for s in symbols if s in series]
    while True:
        print_cancer_cells()
        if genes:
            print("\n  " + tr("cancer_cells.genes") + ":")
        for number, gene in enumerate(genes, start=1):
            print(f"   {number}] {Fore.CYAN}{gene['symbol']:<6}{Style.RESET_ALL} {gene_label(gene['symbol'], gene['name'])}")
        gene = pick(genes, "karyotype.choose_gene")
        if gene is None:
            return
        show_gene_card(gene["id"])


def database_menu():
    menu("app.database_title", {
        "C": ("menu.database.catalog", db_catalog),
        "1": ("menu.database.import", db_import),
        "2": ("menu.database.gene", db_gene),
        "3": ("menu.database.compare", db_compare),
        "4": ("menu.database.search", db_search),
        "5": ("menu.database.disease", db_disease),
        "6": ("menu.database.pocket", db_pocket),
        "7": ("menu.database.list", db_list),
        "8": ("menu.database.karyotype", db_karyotype),
        "9": ("menu.database.cancer_cells", db_cancer_cells),
    }, back_key="menu.back")


# ---------- Cuerpo humano ----------
BODY_RESULTS = 25          # resultados de una búsqueda
BODY_LIST = 40             # piezas de un sistema que se enumeran
BODY_CELLS = 8             # tipos de célula en la ficha (el resto, con [5])
BODY_GENES = 8             # genes por célula
_anatomy: dict = {}        # cuerpo -> conexión (se abre la primera vez que hace falta)


def current_body() -> str:
    """El cuerpo elegido (opción A → 5), que se recuerda en settings.json; si no, el de siempre."""
    return anatomy.body_of(settings.load().get("body"))


def anatomy_conn(body: str | None = None):
    """«Cuerpo humano» del cuerpo elegido, abierto la primera vez que hace falta (None si no está
    preparado)."""
    body = body or current_body()
    if body not in _anatomy:
        try:
            _anatomy[body] = anatomy.open_anatomy(body=body)
        except anatomy.AnatomyMissing as exc:
            exists = anatomy.database_file(body).is_file()
            warning(tr("anatomy.old") if exists else tr("anatomy.missing", path=exc))
            return None
    return _anatomy[body]


def body_name(body: str | None = None) -> str:
    return tr(f"anatomy.bodies.{body or current_body()}.name")


def choose_body():
    """Opción A → 5: el hombre completo (BodyParts3D) o el hombre o la mujer del HRA."""
    ready = anatomy.available_bodies()
    print("\n        " + tr("anatomy.choose_body_title"))
    for number, body in enumerate(anatomy.BODIES, start=1):
        mark = " ←" if body == current_body() else ""
        missing = "" if body in ready else f"  {Style.DIM}({tr('anatomy.body_not_ready')}){Style.RESET_ALL}"
        print(f"    {number}] {Style.BRIGHT}{tr(f'anatomy.bodies.{body}.name')}{Style.RESET_ALL}{mark}{missing}")
        print(f"       {Style.DIM}{tr(f'anatomy.bodies.{body}.note')}{Style.RESET_ALL}")
    body = pick(list(anatomy.BODIES), "anatomy.choose")
    if body is None:
        return
    settings.save({"body": body})
    print(tr("anatomy.body_chosen", body=body_name(body)))
    if body not in ready:
        warning(tr("anatomy.missing", path=anatomy.database_file(body)))


def series_symbols() -> frozenset:
    from dnainvent.database.catalog import CATALOG_GENES
    return frozenset(CATALOG_GENES)


def body_label(item: dict) -> str:
    """El nombre escrito a mano; si no lo hay, el inglés con la marca."""
    if item.get("label"):
        return item["label"]
    mark = tr("cards.english_name")
    return f"{item['name']} {Style.DIM}{mark}{Style.RESET_ALL}" if mark else item["name"]


def anatomy_menu():
    menu("app.anatomy_title", {
        "1": ("menu.anatomy.search", anatomy_search),
        "2": ("menu.anatomy.systems", anatomy_systems),
        "3": ("menu.anatomy.viewer", lambda: open_body_3d()),
        "4": ("menu.anatomy.last", anatomy_last),
        "5": (lambda: tr("menu.anatomy.body", body=body_name()), choose_body),
        "6": ("menu.anatomy.families", anatomy_families),
        "7": ("menu.anatomy.perturbations", anatomy_perturbations),
    }, back_key="menu.back")


def anatomy_families(keys: list[str] | None = None):
    """Las 11 familias de células (#68) o, desde la ficha de un órgano, solo las suyas (keys)."""
    families = [f for f in cell_families.families(tr.language) if keys is None or f["key"] in keys]
    while True:
        print("\n        " + tr("anatomy.families.title"))
        for number, f in enumerate(families, start=1):
            print(f"    {number:>2}] {f['name']}")
        chosen = pick(families, "anatomy.families.choose")
        if chosen is None:
            return
        print_cell_family(chosen)
        bodies = chosen["bodies"]               # las sexuales, en dos: ovarios y testículos
        options = [(str(n), tr("anatomy.families.view") + (f" ({body_name(b)})" if len(bodies) > 1 else ""))
                   for n, b in enumerate(bodies, start=1)]
        while (choice := card_choice(options)) != "0":
            view_cell_family(chosen["key"], bodies[int(choice) - 1])


def view_cell_family(key: str, body: str):
    """«Ver en el cuerpo»: abre el visor 3D con los sitios principales de la familia iluminados."""
    conn = anatomy_conn(body)
    if conn is None:
        return
    found = cell_families.places(conn, key, body, tr.language)
    names = ", ".join(cell_families.place_name(p, tr) for p in found["places"])
    print(paragraph(tr("anatomy.families.places", places=names)))
    if found["marrow"]:
        print(Style.DIM + paragraph(tr("anatomy.families.marrow")) + Style.RESET_ALL)
    open_body_3d(family=key, body=body)


def print_cell_family(family: dict):
    card_header(family["name"], tr("anatomy.families.title"))
    print(paragraph(family["what"]))
    for key in ("does", "where"):
        print("\n  " + Style.BRIGHT + tr(f"anatomy.families.{key}") + Style.RESET_ALL)
        print(paragraph(family[key]))
    print("\n  " + Style.BRIGHT + tr("anatomy.families.types") + Style.RESET_ALL)
    for kind in family["types"]:
        print(f"   · {Fore.CYAN}{kind['name']}{Style.RESET_ALL}")
        print(paragraph(kind["text"], indent="     "))
    print("\n  " + Style.BRIGHT + tr("anatomy.families.fact") + Style.RESET_ALL)
    print(paragraph(family["fact"]))
    print(" " + "─" * CARD_WIDTH)
    print(Style.DIM + paragraph(tr("anatomy.families.disclaimer")) + "\n"
          + paragraph(tr("anatomy.families.source")) + Style.RESET_ALL)


# ---------- Qué le pasa a una célula (#77) ----------
GENE_COLUMN = 11               # ancho del símbolo del gen en la tabla de dos columnas


def anatomy_perturbations():
    """Los ejemplos precalculados con CellGemma: qué genes suben y cuáles bajan.

    Cuántos ejemplos hay lo dice el JSON del núcleo (dnainvent/data/cellgemma.json): aquí no hay
    ninguna lista escrita a mano, así que añadir o repetir un ejemplo no toca este archivo.
    """
    examples = cell_perturbations.examples()
    while True:
        print("\n        " + tr("cell_perturbations.title"))
        print(paragraph(tr("cell_perturbations.lead")))
        print(perturbation_notice())
        if not examples:
            print(paragraph(tr("cell_perturbations.empty")))
            return
        for number, item in enumerate(examples, start=1):
            print(f"    {number:>2}] {cell_perturbations.title(item, tr.language)}")
        chosen = pick(examples, "cell_perturbations.choose")
        if chosen is None:
            return
        print_perturbation(chosen)
        offer_perturbation_genes(chosen)


def perturbation_notice() -> str:
    """El aviso del precálculo, bien visible: es una simulación de un modelo de IA."""
    return (Fore.YELLOW + paragraph(cell_perturbations.notice(tr.language), indent="  ! ")
            + Style.RESET_ALL)


def perturbation_what(item: dict) -> str:
    """«Se apaga el gen TP53 con CRISPRi», o el fármaco con su dosis."""
    kind = cell_perturbations.kind(item)        # una clase desconocida usa el texto general
    text = tr(f"cell_perturbations.kinds.{kind}", name=item["perturbacion"])
    dose = cell_perturbations.dose(item)
    if dose:
        text += " " + tr("cell_perturbations.dose", dose=dose)
    return text


def print_perturbation(item: dict):
    """La ficha de un ejemplo: la célula, qué se le hace y las dos columnas de genes."""
    card_header(cell_perturbations.title(item, tr.language), tr("cell_perturbations.title"))
    print(perturbation_notice())
    print("\n  " + Style.BRIGHT + tr("cell_perturbations.cell_line") + ": "
          + Style.RESET_ALL + item["linea"])
    line_text = tr(f"cell_perturbations.lines.{item['linea']}")
    if not line_text.startswith("cell_perturbations."):     # una línea nueva puede no tener texto
        print(paragraph(line_text))
    print("\n  " + Style.BRIGHT + tr("cell_perturbations.what") + Style.RESET_ALL)
    print(paragraph(perturbation_what(item)))
    print_perturbation_genes(item)
    # Debajo de las columnas, en gris: explica el número y por qué a veces no va con su columna.
    # Secundario a propósito; el aviso de que es una simulación de IA es el que manda.
    print(Style.DIM + paragraph(tr("cell_perturbations.change_help")) + "\n"
          + paragraph(tr("cell_perturbations.columns_help")) + Style.RESET_ALL)
    print(" " + "─" * CARD_WIDTH)
    print(Style.DIM + "  " + tr("cell_perturbations.model",
                                model=cell_perturbations.model(),
                                date=cell_perturbations.computed_on(),
                                version=cell_perturbations.version())
          + "\n  " + tr("cell_perturbations.credits") + "\n"
          + "\n".join(f"   · {source}" for source in cell_perturbations.credits()) + Style.RESET_ALL)


def print_perturbation_genes(item: dict):
    """Los que suben y los que bajan, uno al lado del otro."""
    up, down = item["suben"], item["bajan"]
    print("\n  " + Style.BRIGHT + f"{tr('cell_perturbations.up'):<{GENE_COLUMN + 9}}"
          + tr("cell_perturbations.down") + Style.RESET_ALL)
    for first, second in zip_longest(up, down, fillvalue=None):
        print("  " + gene_change(first) + "  " + gene_change(second))


def gene_change(gene: dict | None) -> str:
    """'TP53        +0,22', con el color de la dirección del cambio."""
    if gene is None:
        return " " * (GENE_COLUMN + 7)
    value = gene["lfc"]
    color = Fore.GREEN if value > 0 else (Fore.RED if value < 0 else Style.DIM)
    sign = "+" if value > 0 else ""
    return f"{gene['gen']:<{GENE_COLUMN}}{color}{sign + tr.decimal(value, 2):>7}{Style.RESET_ALL}"


def offer_perturbation_genes(item: dict):
    """Las fichas del catálogo de los genes que toca el ejemplo (ABL1, TP53, LDLR...)."""
    symbols = cell_perturbations.catalog_genes(item)
    conn = catalog()                              # sin catálogo se lee igual, pero sin fichas
    if conn is None or not symbols:
        return
    series = {gene["symbol"]: gene for gene in queries.genes(conn)}
    genes = [series[symbol] for symbol in symbols if symbol in series]
    while genes:
        print("\n  " + tr("cell_perturbations.genes") + ":")
        for number, gene in enumerate(genes, start=1):
            print(f"   {number}] {Fore.CYAN}{gene['symbol']:<6}{Style.RESET_ALL} "
                  + gene_label(gene["symbol"], gene["name"]))
        gene = pick(genes, "karyotype.choose_gene")
        if gene is None:
            return
        show_gene_card(gene["id"])


# ---------- Química de la célula (#69) ----------

def option_chemistry():
    """Las cuatro familias de moléculas con las que está hecha una célula, con su ejemplo."""
    families = cell_chemistry.families()
    while True:
        print("\n        " + tr("cell_chemistry.title"))
        print(paragraph(tr("cell_chemistry.lead")))
        print("\n  " + Style.BRIGHT + tr("cell_chemistry.pieces.title") + Style.RESET_ALL)
        print(paragraph(tr("cell_chemistry.pieces.intro")) + "\n")
        for number, family in enumerate(families, start=1):
            print(f"    {number:>2}] {chemistry_name(family['key'])}")
        chosen = pick(families, "cell_chemistry.choose")
        if chosen is None:
            return
        print_chemistry_family(chosen)
        offer_chemistry_3d(chosen)


def chemistry_name(key: str) -> str:
    return tr(f"cell_chemistry.families.{key}.name")


def print_chemistry_family(family: dict):
    key = family["key"]
    card_header(chemistry_name(key), tr("cell_chemistry.title"))
    print(paragraph(tr(f"cell_chemistry.families.{key}.what")))
    for part in ("does", "example"):
        print("\n  " + Style.BRIGHT + tr(f"cell_chemistry.{part}") + Style.RESET_ALL)
        print(paragraph(tr(f"cell_chemistry.families.{key}.{part}")))
    print("\n  " + Style.BRIGHT + tr("cell_chemistry.molecule") + Style.RESET_ALL)
    for info in family["molecules"]:
        print_chemistry_molecule(info)
    print(" " + "─" * CARD_WIDTH)
    print(Style.DIM + paragraph(tr("cell_chemistry.disclaimer")) + "\n  "
          + tr("cell_chemistry.sources") + "\n"
          + "\n".join(f"   {url}" for url in family["sources"]) + Style.RESET_ALL)


def print_chemistry_molecule(info: dict):
    """Una molécula de ejemplo: qué es, su fórmula y de dónde salen sus coordenadas."""
    key = info["key"]
    print(f"   · {Fore.CYAN}{tr(f'cell_chemistry.molecules.{key}.name')}{Style.RESET_ALL}")
    print(paragraph(tr(f"cell_chemistry.molecules.{key}.text"), indent="     "))
    details = []
    if info["formula"]:
        details.append(tr("cell_chemistry.formula", formula=info["formula"]))
    if info["entry"]:
        details.append(tr("cell_chemistry.entry", entry=info["entry"]))
    details.append(tr("cell_chemistry.coordinates", license=info["license"]))
    print(Style.DIM + paragraph(" · ".join(details), indent="     ") + Style.RESET_ALL)


# El microscopio de escritorio sabe abrir ADN y archivos PDB; las moléculas pequeñas (glucosa,
# colesterol, hemo) todavía no, así que de esas se dice dónde se pueden girar.
CHEMISTRY_3D = ("proteins", "nucleic_acids")


def offer_chemistry_3d(family: dict):
    if family["key"] not in CHEMISTRY_3D:
        print(Style.DIM + paragraph(tr("cell_chemistry.only_web")) + Style.RESET_ALL)
        return
    options = [("1", tr("cell_chemistry.view3d"))]
    while card_choice(options) != "0":
        open_chemistry_3d(family["key"])


def open_chemistry_3d(key: str):
    if key == "nucleic_acids":
        explore_in_3d(cell_chemistry.DNA_EXAMPLE)
        return
    missing = launcher.missing_dependencies()
    if missing:
        error(tr("microscope.missing", packages=missing))
        print(tr("microscope.install"))
        return
    launcher.open_pdb_microscope(cell_chemistry.HEMOGLOBIN_FILE, tr.language)
    print(tr("microscope.opening"))


def anatomy_search():
    conn = anatomy_conn()
    if conn is None:
        return
    text = input(tr("anatomy.ask_search")).strip()
    if not text:
        return
    results = body_cards.search(conn, text, tr.language, limit=BODY_RESULTS)
    if not results:
        print(tr("anatomy.no_results", text=text))
        return
    for number, item in enumerate(results, start=1):
        system = tr(f"anatomy.systems.{item['system']}") if item["system"] else ""
        print(f"   {number:>2}] {body_label(item)}{Style.DIM}  · {system} · "
              f"{tr.count(item['pieces'], 'piece')}{Style.RESET_ALL}")
    item = pick(results, "anatomy.choose")
    if item is not None:
        show_body_card(item["fma"])


def anatomy_systems():
    conn = anatomy_conn()
    if conn is None:
        return
    systems = body_cards.systems(conn)
    keys = {s["key"] for s in systems}
    missing = [k for k, _ in SYSTEMS if k not in keys and k != "other"]
    while True:
        print("\n        " + tr("menu.anatomy.systems") + f"{Style.DIM} · {body_name()}{Style.RESET_ALL}")
        for number, s in enumerate(systems, start=1):
            name = tr(f"anatomy.systems.{s['key']}")
            print(f"    {number:>2}] {name:<28}{Style.DIM}"
                  f"{tr.count(s['pieces'], 'piece')}{Style.RESET_ALL}")
        if missing:                          # los cuerpos del HRA no tienen todas las capas
            print(Style.DIM + paragraph(tr("anatomy.body_missing_layers", layers=", ".join(
                tr(f"anatomy.systems.{k}").lower() for k in missing))) + Style.RESET_ALL)
        system = pick(systems, "anatomy.choose_system")
        if system is None:
            return
        text = input(tr("anatomy.filter")).strip()
        items = body_cards.system_concepts(conn, system["key"], tr.language, text)
        for number, item in enumerate(items[:BODY_LIST], start=1):
            print(f"   {number:>2}] {body_label(item)}")
        if len(items) > BODY_LIST:
            print("   " + tr("anatomy.more", count=len(items) - BODY_LIST))
        item = pick(items[:BODY_LIST], "anatomy.choose")
        if item is not None:
            show_body_card(item["fma"])


def open_body_3d(select: str | None = None, family: str | None = None, body: str | None = None):
    body = body or current_body()
    missing = launcher.missing_body_dependencies()
    if missing:
        error(tr("anatomy.viewer_missing", packages=missing))
        return
    if anatomy_conn(body) is None:
        return
    launcher.open_body_viewer(tr.language, select, body, family)
    print(tr("anatomy.viewer_opening"))


def anatomy_last():
    import json
    try:
        chosen = json.loads(anatomy.selection_file().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        chosen = None
    if not chosen or not chosen.get("fma"):
        print(tr("anatomy.no_selection"))
        return
    body = anatomy.body_of(chosen.get("body"))
    if body != current_body():              # lo último del visor es de otro cuerpo: se cambia a ese
        settings.save({"body": body})
        print(tr("anatomy.body_chosen", body=body_name(body)))
    if anatomy_conn(body) is None:
        return
    show_body_card(chosen["fma"])


def print_body_cells(card: dict, everything: bool = False):
    cells = card["cells"]
    print("\n  " + Style.BRIGHT + tr("anatomy.card.cells_title") + Style.RESET_ALL)
    if not cells["cells"]:
        print(paragraph(tr("anatomy.card.no_cells")))
        return
    if cells["source"] == "tissue":
        intro = tr("anatomy.card.cells_tissue", tissue=tr(f"anatomy.tissues.{cells['tissue']}"))
    elif cells["source"] == "organ":
        intro = tr("anatomy.card.cells_organ", name=cells["found_at"]["label"] or cells["found_at"]["name"])
    else:
        intro = tr("anatomy.card.cells_own_parts" if cells["in_parts"] else "anatomy.card.cells_own")
    print(paragraph(intro))
    shown = cells["cells"] if everything else cells["cells"][:BODY_CELLS]
    for cell in shown:
        print("   · " + body_label(cell))
        if cell["genes"]:
            genes = [(Fore.YELLOW + "★" + g["symbol"] + Style.RESET_ALL) if g["series"] else g["symbol"]
                     for g in cell["genes"][:BODY_GENES]]
            extra = len(cell["genes"]) - BODY_GENES
            if extra > 0:
                genes.append(tr("anatomy.card.more_genes", count=extra))
            print("     " + Fore.CYAN + ", ".join(genes) + Style.RESET_ALL)
    if len(cells["cells"]) > len(shown):
        print("   " + tr("anatomy.card.more_cells", count=len(cells["cells"]) - len(shown)))
    if card["series_genes"]:
        print("\n  " + tr("anatomy.card.series"))
    print(Style.DIM + paragraph(tr("anatomy.card.what_genes")) + Style.RESET_ALL)


def show_body_card(fma: str):
    conn = anatomy_conn()
    if conn is None:
        return
    card = body_cards.concept_card(conn, fma, tr.language, series_symbols())
    if card is None:
        return
    system = tr(f"anatomy.systems.{card['system']}") if card["system"] else ""
    card_header(card["label"] or card["name"], system)
    if card["label"]:
        print(Style.DIM + "  " + card["name"] + Style.RESET_ALL)
    rows = [("anatomy.card.pieces", tr.count(card["pieces"], "piece"))]
    if card["size_cm"]:
        rows.append(("anatomy.card.size", tr("anatomy.card.size_value", cm=tr.decimal(card["size_cm"], 1, trim=True))))
    if card["kinds"]:
        rows.append(("anatomy.card.kind", ", ".join(k["label"] or k["name"] for k in card["kinds"][:3])))
    if card["part_of"]:
        rows.append(("anatomy.card.part_of", ", ".join(p["label"] or p["name"] for p in card["part_of"][:3])))
    if card["parts"]:
        names = [p["label"] or p["name"] for p in card["parts"][:6]]
        more = len(card["parts"]) + card["more_parts"] - len(names)
        rows.append(("anatomy.card.parts", ", ".join(names) + (f" (+{more})" if more > 0 else "")))
    print()
    print_labeled(rows, indent="  ")
    print_body_cells(card)
    sources = tr("anatomy.card.sources_tissue" if card["cells"]["source"] == "tissue" else "anatomy.card.sources_asctb")
    print(" " + "─" * CARD_WIDTH)
    hra = card.get("body", "").startswith("hra")
    disclaimer = f"anatomy.card.disclaimer_{card['body']}" if hra else "anatomy.card.disclaimer"
    print(Style.DIM + paragraph(tr(disclaimer)) + "\n"
          + paragraph(tr("anatomy.card.sources_hra" if hra else "anatomy.card.sources", cells=sources))
          + Style.RESET_ALL)
    print_links(card["links"])

    while True:
        options = [("1", tr("anatomy.card.menu.view3d"))]
        if card["parts"]:
            options.append(("2", tr("anatomy.card.menu.parts")))
        if card["part_of"]:
            options.append(("3", tr("anatomy.card.menu.part_of")))
        if card["series_genes"]:
            options.append(("4", tr("anatomy.card.menu.gene")))
        if len(card["cells"]["cells"]) > BODY_CELLS:
            options.append(("5", tr("anatomy.card.menu.cells")))
        families = [c["family"] for c in card["cells"]["cells"]]
        if families:
            options.append(("6", tr("anatomy.families.menu")))
        choice = card_choice(options)
        if choice == "0":
            return
        if choice == "1":
            open_body_3d(fma)
        elif choice in ("2", "3"):
            items = card["parts"] if choice == "2" else card["part_of"]
            for number, item in enumerate(items, start=1):
                print(f"   {number:>2}] {body_label(item)}")
            item = pick(items, "anatomy.card.choose_part")
            if item is not None:
                show_body_card(item["fma"])
                return
        elif choice == "4":
            for number, symbol in enumerate(card["series_genes"], start=1):
                print(f"   {number}] {symbol}")
            symbol = pick(card["series_genes"], "anatomy.card.choose_gene")
            if symbol is not None:
                open_series_gene(symbol)
        elif choice == "6":
            anatomy_families(families)
        else:
            print_body_cells(card, everything=True)


def open_series_gene(symbol: str):
    """La ficha completa de un gen de serie (la de «Genes reales»)."""
    conn = catalog()
    if conn is None:
        return
    gene = next((g for g in queries.genes(conn) if g["symbol"] == symbol), None)
    if gene is not None:
        show_gene_card(gene["id"])


def option_language():
    choose_language()
    print(tr("language.changed"))


def choose_language():
    """Muestra los idiomas, cambia al elegido y lo guarda para la próxima vez."""
    languages = available_languages()
    print("\n" + " / ".join(Translator(code)("language.choose") for code in languages))
    codes = list(languages)
    for number, code in enumerate(codes, start=1):
        print(f"    {number}] {languages[code]}")
    choice = ask_int(tr("common.choose_option"), minimum=1, maximum=len(codes))
    set_language(codes[choice - 1])
    settings.save({"language": tr.language})


def set_language(language: str):
    global tr
    tr = Translator(language)


# ---------- Submenú de herramientas ----------

def tool_find():
    dna = ask_dna()
    target = ask_dna("prompts.search")
    positions = tools.find_positions(dna, target)
    print(highlight(dna, positions, len(target)))
    print(tr("find.found", count=len(positions), positions=[p + 1 for p in positions]))


def tool_similarity():
    first = ask_dna("prompts.first_dna")
    second = ask_dna("prompts.second_dna")
    cells = len(first) * len(second)
    if cells > ALIGNMENT_WARNING and not confirm("align.confirm", cells=cells):
        return

    result = alignment.align(first, second)
    show_alignment(result)
    print_labeled([
        ("align.identity", f"{tr.decimal(result.identity, 2)} % ({result.matches}/{result.length})"),
        ("align.mismatches", str(result.mismatches)),
        ("align.gaps", str(result.gaps)),
        ("align.score", str(result.score)),
    ])


def show_alignment(result: alignment.Alignment):
    print()
    for start in range(0, result.length, LINE_WIDTH):
        end = start + LINE_WIDTH
        top, mid, bottom = result.first[start:end], result.markup[start:end], result.second[start:end]
        print("  " + "".join(color_aligned(a, b) for a, b in zip(top, bottom)) + Style.RESET_ALL)
        print("  " + mid)
        print("  " + "".join(color_aligned(b, a) for a, b in zip(top, bottom)) + Style.RESET_ALL)
        print()


def color_aligned(base: str, other: str) -> str:
    """Verde si coincide, amarillo si es una sustitución, rojo si hay hueco."""
    if alignment.GAP in (base, other):
        return Fore.RED + base
    return (Fore.GREEN if base == other else Fore.YELLOW) + base


def tool_permutations():
    dna = ask_dna()
    r = ask_int(tr("prompts.permutation_size"), minimum=1)
    if r > len(dna):
        print(tr("permutations.too_big", size=r, length=len(dna)))
        return
    total = tools.count_permutations(dna, r)
    positional = tools.count_positional_permutations(dna, r)
    print_labeled([("permutations.positional", tr.number(positional)),
                   ("permutations.distinct", tr.number(total))])
    if positional > total:
        print(tr("permutations.avoided", count=positional - total))
    if total > PERMUTATION_WARNING and not confirm("permutations.confirm"):
        return
    for p in tools.iter_permutations(dna, r):
        print(p)


def show_being(title_key: str, bit_string: str):
    print("\n" + tr(title_key))
    print_labeled([("bits.label_bits", color_bits(bit_string)),
                   ("bits.label_dna", color_dna(sequences.from_binary(bit_string)))], indent="  ")


def tool_bits():
    n = ask_int(tr("prompts.being_size"), minimum=1)
    original, _, elapsed = bits.generate_being(n)
    current = original  # estado actual: cada operación parte de aquí y lo actualiza
    show_being("bits.generated", current)

    def apply(title_key: str, transform) -> str:
        """Aplica transform al estado actual, lo guarda y devuelve el estado anterior."""
        nonlocal current
        previous, current = current, transform(current)
        show_being(title_key, current)
        return previous

    def reverse_complement_step():
        previous = apply("bits.both", lambda b: bits.flip(bits.reverse_blocks(b)))
        check = sequences.from_binary(current) == sequences.reverse_complement(
            sequences.from_binary(previous))
        print("  " + tr("bits.check", result=check))

    def restore():
        nonlocal current
        current = original
        show_being("bits.restored", current)

    def show_time():
        print("\n" + tr("bits.time", bits=len(original),
                        ms=tr.decimal(elapsed * 1000, 3),
                        us=tr.decimal(elapsed / len(original) * 1e6, 3)))

    menu("app.bits_title", {
        "1": ("menu.bits.time", show_time),
        "2": ("menu.bits.flip", lambda: apply("bits.flip", bits.flip)),
        "3": ("menu.bits.reverse", lambda: apply("bits.reverse", bits.reverse_blocks)),
        "4": ("menu.bits.both", reverse_complement_step),
        "5": ("menu.bits.restore", restore),
    }, back_key="menu.back")


def tools_menu():
    menu("app.tools_title", {
        "1": ("menu.tools.find", tool_find),
        "2": ("menu.tools.align", tool_similarity),
        "3": ("menu.tools.permutations", tool_permutations),
        "4": ("menu.tools.bits", tool_bits),
    }, back_key="menu.back")


# ---------- Motor de menús ----------

def menu(title_key: str, items: dict[str, tuple[str, callable]], back_key: str) -> None:
    """Muestra un menú hasta que el usuario elige 0.

    items: tecla -> (clave del texto, o una función que lo da, y función). Los textos se traducen cada vez
    que se dibuja el menú, así un cambio de idioma se ve al momento.
    """
    while True:
        print(f"\n        {tr(title_key)}")
        for key, (label_key, _) in items.items():
            print(f"    {key}] {label_key() if callable(label_key) else tr(label_key)}")
        print(f"    0] {tr(back_key)}")
        choice = input(tr("common.choose_option")).strip().upper()
        if choice == "0":
            return
        if choice not in items:
            print(tr("common.invalid_option"))
            continue
        items[choice][1]()


def run(language: str | None = None) -> None:
    """language: el de --lang. Si no se indica, el guardado; y la primera vez, se pregunta."""
    init()
    try:
        saved = settings.language()
        if language:
            set_language(language)
        elif saved in available_languages():
            set_language(saved)
        else:
            set_language(DEFAULT_LANGUAGE)
            choose_language()
        menu("app.title", {
            "1": ("menu.main.complement", option_complement),
            "2": ("menu.main.transcribe", option_transcribe),
            "3": ("menu.main.translate", option_translate),
            "4": ("menu.main.crispr", option_crispr),
            "5": ("menu.main.to_binary", option_binary),
            "6": ("menu.main.from_binary", option_from_binary),
            "7": ("menu.main.microscope", option_microscope),
            "8": ("menu.main.protein", option_protein),
            "9": ("menu.main.database", database_menu),
            "A": ("menu.main.anatomy", anatomy_menu),
            "Q": ("menu.main.chemistry", option_chemistry),
            "*": ("menu.main.tools", tools_menu),
            "L": ("menu.main.language", option_language),
        }, back_key="menu.main.exit")
    except (KeyboardInterrupt, EOFError):
        print()
    print(tr("app.goodbye"))
    sys.exit(0)
