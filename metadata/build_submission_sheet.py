"""Gera a planilha de metadados de submissão (amostras, registros, dados gerais).
Pré-preenche só o que está documentado nos arquivos do projeto; o resto fica em branco.
Executar na raiz do mitogenome_pipeline, com openpyxl: python3 metadata/build_submission_sheet.py
Não sobrescreve a planilha existente (para não apagar o que já foi preenchido).
Dependências: openpyxl. A leitura dos GenBank usa só a linha LOCUS e as features (sem Biopython)."""
import csv, re, sys
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.worksheet.datavalidation import DataValidation

OUT = Path("metadata/submission_metadata_20261203.xlsx")
if OUT.exists():
    sys.exit(f"{OUT} já existe; não sobrescrevo")

manifest = {r["biological_code"].zfill(3): r for r in csv.DictReader(open("metadata/sample_manifest.tsv"), delimiter="\t")}
current = list(csv.DictReader(open("curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t"))

NP = "NOVOPlasty 4.3.1"
ROT = "rotação para início em 12S"
# (montador, candidato/execução, semente e k, alterações na sequência montada)
# Origem conferida em 2026-12-03 por comparação exata das sequências (rotação/fita) e pelas tabelas em reports/.
ASSEMBLY = {
    "079": (NP, "C003", "seed_A, k=33", ROT + "; 1 correção por reads (Y>C em COX1, reports/79_final_read_backed_correction.tsv)"),
    "164": (NP, "C009", "seed_A, k=21", "nenhuma"),
    "211": (NP, "execução piloto, contig 1", "k=21", "nenhuma"),
    "230": ("MitoFinder 1.4.1 com MEGAHIT 1.2.7", "Nbrunoi_MitoFinder", "", "nenhuma"),
    "269": (NP, "C010", "seed_B, k=21", "permutação circular (reports/269_final_sequence_provenance.tsv)"),
    "283A": (NP, "C013", "seed_B, k=33", "nenhuma"),
    "283B": ("SPAdes 4.2.0 (--sc --careful, reads recrutadas)", "sample283_autologous_mt_recruitment", "", "nenhuma"),
    "284": (NP, "C021", "seed_C, k=39", "nenhuma"),
    "322": (NP, "C028", "seed_A, k=33", "nenhuma (ordem original)"),
    "341": (NP, "C033", "seed_B, k=21", ROT),
    "342": (NP, "C035", "seed_A, k=21", ROT),
    "348": (NP, "C079", "seed_A, k=27", "reverso-complemento; sem rotação"),
    "355": (NP, "C041", "seed_A, k=45", ROT + "; 2 correções por reads (reports/co784_341_342_355_final_sequence_provenance.tsv)"),
}

FONT = "Arial"
FILL_INPUT = PatternFill("solid", fgColor="FFF2CC")
FILL_KNOWN = PatternFill("solid", fgColor="E7E6E6")
FILL_HEAD = PatternFill("solid", fgColor="1F4E78")
THIN = Side(style="thin", color="BFBFBF")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)


def table(ws, columns, rows, freeze="C2"):
    """columns: (título, largura, preencher?)"""
    for j, (title, width, _) in enumerate(columns, 1):
        c = ws.cell(1, j, title)
        c.font = Font(name=FONT, bold=True, color="FFFFFF")
        c.fill, c.border = FILL_HEAD, BORDER
        c.alignment = Alignment(wrap_text=True, vertical="top")
        ws.column_dimensions[c.column_letter].width = width
    for i, row in enumerate(rows, 2):
        for j, ((_, _, fill), value) in enumerate(zip(columns, row), 1):
            c = ws.cell(i, j, value)
            c.font = Font(name=FONT)
            c.fill, c.border = (FILL_INPUT if fill else FILL_KNOWN), BORDER
            c.alignment = Alignment(wrap_text=True, vertical="top")
            if fill:
                c.number_format = "@"  # texto: evita que datas e números sejam convertidos
    ws.freeze_panes = freeze
    ws.row_dimensions[1].height = 45


def dropdown(ws, columns, title, options, n_rows):
    letter = ws.cell(1, [c[0] for c in columns].index(title) + 1).column_letter
    dv = DataValidation(type="list", formula1='"' + ",".join(options) + '"', allow_blank=True, showErrorMessage=True)
    ws.add_data_validation(dv)
    dv.add(f"{letter}2:{letter}{n_rows + 1}")


wb = Workbook()
readme = wb.active
readme.title = "Leia-me"
readme.column_dimensions["A"].width = 34
readme.column_dimensions["B"].width = 100
lines = [
    ("Metadados de submissão: mitogenomas de anuros", ""),
    ("Gerada em", "2026-12-03, por metadata/build_submission_sheet.py"),
    ("", ""),
    ("Células amarelas", "preencher."),
    ("Células cinzas", "pré-preenchidas a partir dos arquivos do projeto; conferir, e anotar correções nas observações."),
    ("Quando não souber", "escrever: desconhecido. Quando não couber: não se aplica. Não estimar nem deduzir."),
    ("Datas", "digitar como texto no formato DD-Mmm-AAAA, com o mês em inglês."),
    ("Aba Amostras", "uma linha por espécime (12). A 283 é um espécime com dois registros."),
    ("Aba Registros", "uma linha por registro GenBank (13)."),
    ("Aba Submissão", "dados comuns a todos os registros."),
    ("Antes de divulgar", "conferir com a instituição o cadastro no SisGen (Lei 13.123/2015) e a autorização SISBIO."),
    ("", ""),
    ("EXEMPLO DE FORMATO (FICTÍCIO)", "não são dados de nenhuma amostra do projeto"),
    ("specimen_voucher", "INSTITUICAO:Colecao:0000"),
    ("geo_loc_name", "Brazil: Estado, Município, localidade"),
    ("lat_lon", "10.1234 S 40.5678 W"),
    ("collection_date", "05-Mar-2000"),
    ("collected_by / identified_by", "N. Sobrenome"),
    ("tissue_type", "liver"),
    ("sex", "female"),
    ("dev_stage", "adult"),
]
for i, (a, b) in enumerate(lines, 1):
    for j, v in enumerate((a, b), 1):
        c = readme.cell(i, j, v)
        c.font = Font(name=FONT, bold=(j == 1), size=14 if i == 1 else 11)
        c.alignment = Alignment(wrap_text=i > 1, vertical="top")
readme["A4"].fill, readme["A5"].fill = FILL_INPUT, FILL_KNOWN

# ---- Amostras
cols = [("Código", 9, False), ("Táxon (manifesto)", 26, False),
        ("Táxon confere com o voucher?", 15, True), ("Táxon corrigido (se mudar)", 22, True),
        ("specimen_voucher", 24, True), ("isolate / número de campo", 18, True), ("geo_loc_name", 34, True),
        ("lat_lon", 20, True), ("collection_date", 15, True), ("collected_by", 20, True), ("identified_by", 20, True),
        ("tissue_type", 13, True), ("sex", 10, True), ("dev_stage", 11, True), ("Autorização SISBIO", 18, True),
        ("Cadastro SisGen", 18, True), ("BioSample (após criar)", 18, True), ("SRA (após depositar)", 18, True),
        ("Observações", 30, True), ("Família (manifesto)", 16, False), ("Amostra no sequenciamento", 26, False),
        ("Projeto de sequenciamento", 14, False), ("Tipo de read", 16, False), ("R1", 60, False), ("R2", 60, False)]
codes = list(dict.fromkeys(r["sample"].rstrip("AB") for r in current))
rows = []
for code in codes:
    m = manifest[code]
    rows.append([code, m["species"]] + [None] * 17 + [m["family"], m["sequencing_sample"], m["sequencing_project"],
                                                      m["read_type"], m["R1"], m["R2"]])
ws = wb.create_sheet("Amostras")
table(ws, cols, rows)
dropdown(ws, cols, "Táxon confere com o voucher?", ["sim", "não", "pendente"], len(rows))

# ---- Registros
cols = [("Registro", 10, False), ("Código da amostra", 10, False), ("Táxon (manifesto)", 26, False),
        ("Declarar completude", 15, True), ("Incluir na submissão?", 13, True), ("Cobertura média (a calcular)", 15, True),
        ("Acesso GenBank (após submeter)", 18, True), ("Observações", 30, True),
        ("Tamanho (bp)", 11, False), ("Topologia no arquivo", 11, False), ("CDS", 6, False), ("tRNA", 6, False),
        ("rRNA", 6, False), ("Montador", 30, False), ("Candidato / execução", 24, False), ("Semente e k", 14, False),
        ("Alterações na sequência montada", 48, False), ("GenBank atual", 70, False), ("SHA-256 do GenBank", 68, False)]
rows = []
for r in current:
    text = Path(r["current_file"]).read_text()
    locus = text.split("\n", 1)[0].split()
    count = {k: len(re.findall(rf"^ {{5}}{k} ", text, re.M)) for k in ("CDS", "tRNA", "rRNA")}
    code = r["sample"].rstrip("AB")
    asm = ASSEMBLY[r["sample"]]
    rows.append([r["sample"], code, manifest[code]["species"], None, None, None, None, None,
                 int(locus[locus.index("bp") - 1]), "circular" if "circular" in locus else "linear",
                 count["CDS"], count["tRNA"], count["rRNA"], *asm, r["current_file"], r["sha256"]])
ws = wb.create_sheet("Registros")
table(ws, cols, rows, freeze="D2")
dropdown(ws, cols, "Declarar completude", ["completo", "parcial", "a decidir"], len(rows))
dropdown(ws, cols, "Incluir na submissão?", ["sim", "não", "a decidir"], len(rows))

# ---- Submissão
cols = [("Campo", 38, False), ("Valor", 60, True), ("Orientação", 90, False)]
fields = [
    ("Autores da sequência (na ordem)", "Sobrenome, Iniciais."),
    ("Autores do artigo (na ordem)", "Se ainda não houver artigo, repetir os autores da sequência."),
    ("Autor de contato: nome", "Registro do projeto: responsável Thiago Mafra Batista (INMA); parceria Prof. Luiz Norberto Weber (UFSB)."),
    ("Autor de contato: e-mail", ""),
    ("Instituição e departamento", ""),
    ("Endereço, cidade, estado, CEP, país", ""),
    ("Título do artigo ou da submissão", ""),
    ("Situação da publicação", "unpublished, in press ou published."),
    ("Data de liberação no GenBank", "Imediata ou uma data."),
    ("BioProject (se já existir)", "Não inventar: deixar em branco até o NCBI fornecer."),
    ("Título e descrição do BioProject", ""),
    ("Financiamento (agência e número)", ""),
    ("Empresa ou centro de sequenciamento", ""),
    ("Modelo do sequenciador", "Confirmar com a empresa. Os cabeçalhos dos FASTQ trazem o identificador LH00330, não o modelo."),
    ("Kit de preparo de biblioteca", ""),
    ("Método de extração de DNA", ""),
    ("Aprovação CEUA (se houver)", ""),
    ("Método de anotação (como descrever)", "Confirmar o texto final; as versões atuais passaram por curadoria manual de limites e identidade de tRNAs."),
]
table(wb.create_sheet("Submissão"), cols, [[f, None, g] for f, g in fields], freeze="B2")

for ws in wb.worksheets[1:]:
    ws.page_setup.orientation = "landscape"
wb.save(OUT)
print("gravado:", OUT)
