<p align="center">
  <img src="docs/logo.png" alt="Logo de DNAinvent" width="140">
</p>

<h1 align="center">DNAinvent</h1>

<p align="center"><strong>Herramientas para secuencias de ADN y ARN.</strong></p>

<p align="center">
  <a href="https://relativedevelopers.com/dnainvent/"><strong>🌐 Página web de DNAinvent</strong></a>
  &nbsp;·&nbsp;
  <a href="https://relativedevelopers.com/">Relative Developers</a>
</p>

<p align="center">
  <img alt="Web, Windows, macOS y Linux" src="https://img.shields.io/badge/plataformas-web%20%C2%B7%20ordenador-3b82f6">
  <img alt="Python 3.11 o superior" src="https://img.shields.io/badge/python-3.11%2B-3776ab">
  <img alt="Gratis" src="https://img.shields.io/badge/precio-gratis-22c55e">
  <img alt="Catalán, castellano e inglés" src="https://img.shields.io/badge/idiomas-ca%20%C2%B7%20es%20%C2%B7%20en-8b5cf6">
</p>

---

**Escribe una secuencia de ADN y explórala de todas las formas posibles:** transcríbela, tradúcela a proteína, edítala con CRISPR, descubre qué proteína real se le parece… y viaja dentro de ella con un **microscopio 3D**, desde la doble hélice hasta los quarks de un protón.

DNAinvent funciona **en el navegador** y **en la consola de tu ordenador**, y habla **català**,
**castellano** e **English**.

> 🌐 **¿Sin instalar nada?** Úsalo directamente desde la
> [página web de DNAinvent](https://relativedevelopers.com/dnainvent/): pulsa **«Abrir DNAinvent»**.
> La web tiene la doble hélice en 3D, el microscopio 3D, la proteína 3D, los **genes reales**
> (las fichas de los 16 genes de serie y un buscador para cualquier otro gen humano) y la página
> divulgativa *Qué es el ADN*. Este repositorio es el programa completo para tu ordenador.

---

## ✨ Qué puedes hacer

### 🔤 Trabajar con secuencias
- **Doble hélice:** a partir de una hebra, obtén su complementaria y visualízala.
- **Transcripción y traducción:** del ADN al ARN, y del ARN a la cadena de aminoácidos.
- **Codificación binaria:** convierte tu secuencia a ceros y unos.
- **Alineamiento:** compara dos secuencias y mira en qué se parecen.
- **Permutaciones:** genera todas las combinaciones posibles de una secuencia.
- **Edición CRISPR/Cas9:** corta y modifica tu secuencia como lo haría Cas9.

### 🔬 Microscopio 3D
Un viaje en primera persona dentro de tu secuencia, con cuatro niveles de zoom:

| Nivel | Escala | Qué ves |
|---|---|---|
| 1 · Hélice | nanómetros | la molécula completa, con los puentes de hidrógeno en amarillo |
| 2 · Átomo | picómetros | los orbitales del átomo y sus vecinos enlazados |
| 3 · Núcleo | femtómetros | protones y neutrones |
| 4 · Nucleón | 0,1 fm | los quarks, los gluones y el "mar" de partículas |

Puedes moverte libremente o dejar que el **piloto automático** te lleve de un nivel al siguiente (o hasta un quark del tirón). Hay cuatro modos (tecla **M**):

| Modo | Qué ves |
|---|---|
| **Didáctico** | para entenderlo: colores por elemento, enlaces y marcadores |
| **Realista** | más fiel a la física: densidades, sin colores inventados |
| **Atómico** | cada átomo de la hélice (oxígeno, nitrógeno, hidrógeno...) dibujado como el *Átomo en 3D* de AtomicWorld: colores por capa y todas las capas visibles. Dentro de un átomo, **O** muestra sus subniveles uno a uno y **I** sus orbitales p, con los ejes x, y, z; y puedes retroceder (**S**) hasta ver el átomo entero |
| **Plástico 3D** | electrones (e⁻), protones (+), neutrones (0), quarks up (u) y down (d) y gluones (g) como bolas de plástico brillante. Los electrones giran como en el modelo de Bohr: es un modelo de juguete, y el HUD lo explica |

### 🧪 Proteína 3D
Escribe ADN y DNAinvent te dice **qué proteína es**, cuánto se parece a la proteína real más cercana y cómo es su forma plegada (con datos de AlphaFold).
- Si tu secuencia es **inventada** o tiene **mutaciones**, predice su estructura y la compara con la natural: verás qué aminoácidos cambian (por ejemplo `Glu7Val`) y qué zonas se deforman.
- Ábrela en el microscopio y compara las dos **en pantalla partida** o **superpuestas**.
- Guarda las estructuras en formato PDB para usarlas en otros programas.

### 🧬 Genes reales: los 16 genes de serie
Una colección de fichas de **16 genes famosos**, listos para consultar sin conexión: HBB (anemia
falciforme), CFTR (fibrosis quística), BRCA1 y BRCA2 (cáncer de mama y ovario), TP53, HTT
(Huntington), DMD (Duchenne), F8 (hemofilia A), PAH (fenilcetonuria), APOE, LDLR (colesterol
alto familiar), SMN1 (atrofia muscular espinal), G6PD, LCT (la lactosa) y BCR y ABL1 (el
cromosoma Filadelfia). Entre todos, más de 70.000 variantes de ClinVar.

- **Ficha del gen:** qué hace, en qué cromosoma está, cuántas variantes se conocen y de qué tipo,
  con cinco colores (🔴 causan enfermedad · 🟡 efecto incierto · 🟢 sanas · 🔵 especiales, que
  protegen o aumentan el riesgo · ⚪ sin clasificar), sus variantes con nombre propio (HbS, ΔF508…),
  sus enfermedades principales y un **«¿Sabías que…?»**.
- **Ficha de la variante:** el cambio codón a codón (`GAG → GTG`, `Glu → Val`), qué hace en cada
  enfermedad (la **causa**, es **factor de riesgo** o **protege**), su frecuencia en la población y
  el **nivel de revisión** de ClinVar (*mide cuánto se ha revisado la clasificación, no la
  probabilidad de que sea cierta*).
- **La mutación en la proteína 3D:** dónde cae el cambio en la proteína plegada (modelo de
  AlphaFold): si está en la superficie o escondido dentro, qué aminoácidos toca y qué cambia
  (carga, si le gusta el agua, tamaño…). Se abre en el microscopio con el sitio marcado. Se
  enseña la proteína sana con el sitio señalado, no una predicción de la mutada, porque los
  modelos no captan bien el efecto de un solo aminoácido. BRCA2, HTT y DMD no tienen vista 3D:
  son demasiado largas y AlphaFold DB no publica su modelo.
- **Ficha de la enfermedad:** cómo se hereda, cuánta gente la tiene y a qué edad empieza (de
  Orphanet), y sus tratamientos: aprobados, en ensayo, retirados, o nada todavía. Los fármacos se
  separan en los que **actúan sobre la causa** y **otros tratamientos**.
- **Ficha del fármaco:** qué es, sobre qué actúa, en qué fase está y **por qué funciona**,
  explicado con palabras sencillas.
- Todas las fichas tienen **enlaces a sus fuentes** (NCBI, ClinVar, dbSNP, Orphanet, UniProt,
  AlphaFold DB, ChEMBL, RCSB PDB) y en **los tres idiomas**: los nombres de los genes y de las
  enfermedades y las explicaciones están escritos a mano.

> ⚠️ **Es divulgación, no consejo médico.** *Aprobado* quiere decir que el fármaco trata la
> enfermedad, no necesariamente que la cure. Ante cualquier duda de salud, consulta a un
> profesional sanitario.

### 📚 Tu propia base de datos de genes
Además de los genes de serie, puedes importar **cualquier gen** del NCBI con sus variantes y las
enfermedades asociadas, y consultarlo sin conexión.
- **Sana frente a variante:** compara la versión sana de un gen con la mutada, codón a codón. Por ejemplo, en la anemia falciforme: `GAG → GTG`, `Glu → Val`.
- **Buscador** de genes y enfermedades por palabras.
- Para cada variante, qué hace en cada enfermedad: si la **causa**, es **factor de riesgo** o **protege** (la variante de la anemia falciforme, por ejemplo, protege frente a la malaria).
- **Fármacos** (de ChEMBL): los que actúan sobre la proteína del gen y los indicados para cada enfermedad, en qué fase están y cómo actúan. Cada enfermedad dice si tiene tratamiento aprobado, en ensayo o nada todavía. *Aprobado quiere decir que la trata, no necesariamente que la cure. Es divulgación, no consejo médico.*
- **Un fármaco dentro de su proteína:** a partir de una estructura del PDB (por ejemplo 5E83, la hemoglobina de la anemia falciforme con voxelotor), qué aminoácidos lo rodean y cómo lo sujetan: enlace covalente, puente de hidrógeno o contacto hidrófobo, con la distancia medida en el cristal.

### 🫀 Cuerpo humano en 3D *(en desarrollo, versión 2.2)*
Tres cuerpos de referencia, **pieza a pieza**, con el mismo visor y las mismas fichas. Pulsa
cualquier pieza y te dice **qué es, qué células tiene y qué genes las distinguen**.
- **Hombre** (BodyParts3D): completo, 2.234 piezas, con todos los huesos, músculos y nervios.
- **Hombre · HRA** y **Mujer · HRA** (*Human Reference Atlas*, a partir del Visible Human Project):
  órganos muy detallados (918 y 948 piezas: cerebro, ojos, riñones por dentro, hígado por segmentos…;
  la mujer, también útero, ovarios, trompas y mamas), sin el esqueleto completo ni la mayoría de
  músculos. Las capas que un modelo no tiene se dicen, no se rellenan con las de otro.
- **Capas** que se encienden y apagan (15 sistemas, con la casilla «Seleccionar todas»), vista de
  una pieza sola, colores por sistema y fondo claro.
- **Ficha de cada parte:** cuánto mide, de qué forma parte, sus partes y sus células, con los
  **genes marcadores** de cada una. Los genes de serie llevan ★ y llevan a su ficha de «Genes reales».
- **De dónde salen las células:** de las tablas ASCT+B v2.5 del *Human Reference Atlas* cuando tienen esa parte
  (corazón, pulmón, riñón, hígado, timo, próstata…); si no, de lo que forma parte (el ventrículo
  → el corazón); y si tampoco, las **células típicas de su tejido** (músculo esquelético, hueso,
  cartílago…), y la ficha lo dice claramente.
- Buscador por nombre en castellano, catalán o inglés.
- También en la web: [dnainvent.relativedevelopers.com/#body](https://dnainvent.relativedevelopers.com/#body).

> ⚠️ **Es divulgación sobre un cuerpo de referencia**, no sirve para diagnosticar.

---

## 🚀 Instalación

### 1. Lo que necesitas
- **Python 3.11 o superior** ([descárgalo aquí](https://www.python.org/downloads/); en Windows,
  marca *Add Python to PATH* al instalarlo).
- **Git** ([descárgalo aquí](https://git-scm.com/downloads)), o descarga los proyectos como ZIP.
- El proyecto **AtomicWorld**, que aporta la física atómica del microscopio. Si solo quieres la consola, no hace falta (ver paso 3).

### 2. Descarga los proyectos
DNAinvent y AtomicWorld tienen que quedar uno al lado del otro, así:

```
Relative_Developers/
├── project-DNAinvent/DNAinvent
└── project-AtomicWorld/AtomicWorld
```

Abre una terminal en la carpeta donde quieras guardarlos y ejecuta:

```bash
mkdir Relative_Developers
cd Relative_Developers
git clone https://github.com/RelativeDevelopers/DNAinvent.git project-DNAinvent/DNAinvent
git clone https://github.com/RelativeDevelopers/AtomicWorld.git project-AtomicWorld/AtomicWorld
```

> También puedes descargarlos como ZIP con el botón verde **Code → Download ZIP** de cada
> repositorio ([DNAinvent](https://github.com/RelativeDevelopers/DNAinvent) y
> [AtomicWorld](https://github.com/RelativeDevelopers/AtomicWorld)) y descomprimirlos en esas carpetas.

### 3. Instala las dependencias
Entra en la carpeta de DNAinvent y ejecuta:

```bash
cd project-DNAinvent/DNAinvent
pip install -r requirements.txt
```

Esto instala todo, incluido AtomicWorld desde su carpeta.

**¿Solo quieres la consola, sin microscopio?** Basta con:

```bash
pip install colorama
```

### 4. ¡A jugar!

```bash
python main.py
```

La primera vez te preguntará en qué idioma quieres usarlo y lo recordará.

---

## 🎮 Cómo se usa

### La consola
```bash
python main.py              # abre el menú
python main.py --lang ca    # en catalán (también: es, en)
```

En el menú principal tienes todas las herramientas. Algunas destacadas:
- **1] Doble hélice** — al terminar, puedes abrir la hélice en el microscopio.
- **7] Microscopio 3D**
- **8] Proteína 3D**
- **9] Base de datos de genes** → **C] Genes de serie (fichas)** para los 16 genes de serie
- **A] Cuerpo humano** — buscar una parte del cuerpo, recorrerlo por sistemas, abrirlo en 3D, ver la ficha de lo que elegiste en el visor, **5] elegir el cuerpo** (hombre, hombre del HRA o mujer del HRA; se recuerda) y **7] Qué le pasa a una célula** — ejemplos precalculados con CellGemma: a una línea celular de laboratorio se le apaga un gen con CRISPRi o se le da un fármaco, y se ven los genes que suben y los que bajan (es una simulación de un modelo de IA, no un resultado de laboratorio ni consejo médico)
- **Q] Química de la célula** — glúcidos, lípidos, proteínas y ácidos nucleicos, con un ejemplo de cada uno (glucosa, colesterol, hemoglobina y su grupo hemo, ADN); la hemoglobina y el ADN se abren en el microscopio, y todas se pueden girar en la web
- **L] Cambiar idioma**

### El microscopio directamente
```bash
python -m microscope ATGCGTACGTTAGC                  # tu secuencia
python -m microscope ATGC --lang ca --realistic      # en catalán y en modo realista
python -m microscope ATGC --mode plastic             # empezar en otro modo: didactic, realistic, atomic o plastic
python -m microscope <secuencia> --start 120 --count 60   # un tramo de una secuencia larga
python -m microscope --pdb hbb.pdb                   # cualquier proteína guardada en PDB
```

El microscopio muestra hasta **60 pares de bases** (o 150 aminoácidos) a la vez. Si tu secuencia es más larga, eliges desde dónde empezar.

### Controles del microscopio

Los cuatro visores 3D de Relative Developers (Microscopio 3D, Proteína 3D, Cuerpo humano y el Átomo en 3D de
AtomicWorld) usan las mismas teclas, en la consola y en la web: [el estándar común](https://github.com/RelativeDevelopers/AtomicWorld/blob/main/docs/CONTROLES.md).

| Tecla / ratón | Acción |
|---|---|
| **W** / **S** · **Rueda** | avanzar / retroceder · acercarte a saltos |
| **A** / **D** · **Espacio** / **C** | a los lados · subir / bajar |
| **Q** / **E** · **flechas** · **Mayús** | girar sobre ti · mirar · más rápido (mientras la mantienes) |
| **Arrastrar** · **botón derecho** (o **Mayús** + arrastrar) | girar la vista · moverla (lo que arrastras sigue al ratón) |
| **Enter** · **doble clic** / **Mayús + Enter** | 🚀 piloto automático: bajar al siguiente nivel / hasta el final |
| **Retroceso** · **R** | subir al nivel anterior · vista inicial |
| **M** · **Mayús + M** | modo de vista (y al revés) |
| **B** · **L** | fondo claro u oscuro (se recuerda) · «Saber más» de lo que tienes delante |
| **H** · **F** (o **F11**) · **Esc** | ayuda · pantalla completa · parar el piloto automático o salir |
| **O** · **I** | (modo atómico, dentro de un átomo) un subnivel cada vez · un orbital p cada vez |
| **U** · **V** | (comparando proteínas) unir o separar · ver la otra (cambiar el lado que controlas) |

### El cuerpo humano directamente
```bash
python -m bodyviewer                      # el cuerpo entero (el elegido en la consola)
python -m bodyviewer --select FMA7088     # con el corazón elegido (ID de la FMA)
python -m bodyviewer --body hra-female    # la mujer del Human Reference Atlas (o hra-male, bodyparts3d)
```

Las mismas teclas que el microscopio; lo que cambia es que aquí giras **alrededor** de lo que miras.

| Ratón / tecla | Acción |
|---|---|
| **W** / **S** · **Rueda** · **A** / **D** · **Espacio** / **C** | acercarte y alejarte · a los lados · subir y bajar |
| **Q** / **E** · **flechas** · **Mayús** | girar alrededor · mirar · más rápido |
| **Arrastrar** · **botón derecho** (o **Mayús** + arrastrar) | girar · mover (lo que arrastras sigue al ratón) |
| **Clic en una pieza** · **doble clic** · **Esc** | elegirla · centrarla · soltarla (Esc otra vez: salir) |
| **Enter** · **Retroceso** | centrar lo elegido · subir a la parte que lo contiene (de la válvula al corazón) |
| **X** · **T** (o **clic en una capa**) | ver solo lo elegido · todas las capas o ninguna (o una sola) |
| **M** · **B** · **R** | colores por sistema o de un solo color · fondo claro u oscuro · vista inicial |
| **L** · **H** · **F** | mostrar u ocultar la ficha · ayuda · pantalla completa |

Al pulsar una pieza, la consola (**A] Cuerpo humano → 4**) enseña su ficha completa.

---

## 💡 Consejos

- **¿Tienes gráfica NVIDIA en Windows?** Para que el microscopio vaya fluido: *Configuración → Sistema → Pantalla → Gráficos*, añade el `python.exe` que usas y elige **Alto rendimiento**. Al arrancar, la consola te dice qué tarjeta gráfica está usando.
- **Base de datos más rápida:** el NCBI permite 3 consultas por segundo, o 10 si tienes una API key gratuita (cuenta del NCBI → *Settings → API Key Management*). Guárdala en la variable de entorno `NCBI_API_KEY`, nunca en el código.
- **Tus datos se guardan en** `~/.dnainvent/`: el idioma elegido, la base de datos de genes y las descargas. Puedes borrar la base de datos o la caché cuando quieras; se vuelven a crear.

---

## 🔒 Privacidad y conexión a Internet

Casi todo funciona sin conexión. Solo se conecta a Internet para:
- **Identificar proteínas** (búsqueda BLAST en el EBI) y **descargar estructuras** de AlphaFold DB.
- **Importar genes** del NCBI y **fármacos** de ChEMBL (con UniProt para saber cuál es la proteína de cada gen).
- **Descargar estructuras con fármacos** del PDB (RCSB).
- **Ver una mutación en la proteína 3D** (el modelo de AlphaFold DB se descarga la primera vez y se guarda).
- **Construir el catálogo de genes de serie** (solo si lo haces tú: ver *Para desarrolladores*).
- **Preparar «Cuerpo humano»** (una vez: descarga de GitHub las tablas del Human Reference Atlas y Uberon). Después funciona sin conexión.

El EBI y el NCBI piden un correo de contacto en cada búsqueda; se usa el de Relative Developers (`relativedevelopers@gmail.com`), y puedes cambiarlo con la variable de entorno `DNAINVENT_EMAIL`. No se envía nada más.

---

## 🧠 Cuánto hay de real

DNAinvent intenta enseñar ciencia de verdad:
- La doble hélice se construye átomo a átomo con medidas reales del ADN forma B (**10,5 pares por vuelta**, 3,38 Å por par). Los puentes de hidrógeno no están dibujados a mano: salen de la geometría (2 en A–T, 3 en G–C).
- Los orbitales, los núcleos y los quarks usan modelos físicos reales, compartidos con **AtomicWorld**.

Y también tiene sus simplificaciones: los orbitales son los de un átomo aislado, la hélice es ideal (el ADN real varía según la secuencia), el núcleo se modela como una "gota líquida" y el movimiento de los quarks es una ilustración, porque en física cuántica no tienen trayectorias.

---

## 👩‍💻 Para desarrolladores

```bash
python -m pytest            # ejecutar los tests
pip install -e .            # instalar DNAinvent como paquete en otro proyecto
```

```python
from dnainvent import sequences
sequences.transcribe("ATGC")
```

**Estructura del proyecto:**

```
dnainvent/     lógica biológica (secuencias, proteínas, base de datos, física de la escena)
microscope/    microscopio 3D de escritorio
i18n/          traducciones (un JSON por idioma)
ui/            consola y ajustes
tests/         tests automáticos
tools/         scripts auxiliares
```

**¿Quieres añadir un idioma?** Copia `i18n/locales/es.json` con el código del nuevo idioma y traduce los textos. Los tests comprueban que no falte ninguno.

La versión web de DNAinvent está en su propio repositorio, `DNAinvent_web`, que usa este como paquete.

### El catálogo de los genes de serie

Las fichas leen un catálogo ya preparado, `~/.dnainvent/catalog.db` (unos 27 MB; la variable de
entorno `DNAINVENT_CATALOG` permite usar otro). Para construirlo:

```bash
python tools/build_catalog.py                       # los 16 genes (en Windows: tools\build_catalog.bat)
python tools/build_catalog.py --genes HBB,CFTR      # solo algunos
python tools/build_catalog.py --max-variants 200    # prueba rápida, con pocas variantes por gen
```

Descarga los datos de NCBI Gene, ClinVar, RefSeq, UniProt, ChEMBL y Orphanet. Tarda: casi dos
horas para los 16 genes sin API key del NCBI (BRCA1 y BRCA2 tienen miles de variantes), bastante
menos con ella. Respeta los límites de cada servicio y, si se corta, al volver a ejecutarlo sigue
donde lo dejó.

Lo que no sale de las bases de datos está en dos sitios que se pueden corregir sin tocar el resto
del código:

- **`dnainvent/database/texts/`**: los textos escritos a mano. `es.json`, `ca.json` y `en.json`
  tienen las mismas claves (nombres y explicaciones de los genes, variantes con nombre propio,
  nombres de las enfermedades, «por qué funciona» de cada fármaco y notas de tratamiento), y
  `common.json` las fuentes de cada texto. Si falta un texto, la ficha usa el de la fuente, en
  inglés y marcado como tal.
- **`dnainvent/database/curated.py`**: los datos revisados a mano que las fuentes no dan bien:
  fármacos aprobados que ChEMBL no marca, qué fármacos actúan sobre la causa, enfermedades que
  ClinVar llama de varias formas y fármacos retirados (con el país y el año).

El código de la opción 9 está en `dnainvent/database/` (`catalog.py` construye el catálogo,
`cards.py` prepara las fichas y `protein3d.py` sitúa la mutación en la proteína).

### Preparar «Cuerpo humano»

Se prepara una vez en `~/.dnainvent/anatomy/` (unos 45 MB los tres cuerpos; la variable
`DNAINVENT_ANATOMY` permite otra carpeta). El hombre completo queda en esa carpeta y los del HRA en
sus subcarpetas `hra-male/` y `hra-female/`.

1. Descarga de https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/ estos 8 archivos de
   BodyParts3D 4.0 (sin descomprimir) en `../datos/bodyparts3d/`, al lado de la carpeta del programa:
   `isa_parts_list_e.txt`, `partof_parts_list_e.txt`, `isa_inclusion_relation_list.txt`,
   `partof_inclusion_relation_list.txt`, `isa_element_parts.txt`, `partof_element_parts.txt`,
   `isa_BP3D_4.0_obj_99.zip` y `partof_BP3D_4.0_obj_99.zip`.
2. Descarga de https://humanatlas.io/3d-reference-library los dos cuerpos del Human Reference
   Atlas («Body, Female» y «Body, Male», v1.10, en GLB) en `../datos/hra/`:
   `3d-vh-f-united.glb` y `3d-vh-m-united.glb`.
3. Ejecuta:

```bash
pip install fast-simplification          # para reducir los triángulos (solo para prepararlo)
python tools/build_anatomy.py            # en Windows: tools\build_anatomy.bat (los tres cuerpos)
python tools/build_anatomy.py --body hra-female   # o solo uno
```

Tarda un minuto. Se queda con una cuarta parte de los triángulos en BodyParts3D y una décima parte
en el HRA, que trae mallas mucho más finas (`--ratio` para más o menos detalle), y guarda una base
de datos (`anatomy.db`) y las mallas de cada sistema (`meshes/*.dnab`, un formato propio que leen
igual la consola y la web). Las tablas de células (ASCT+B v2.5) y las correspondencias de los
cuerpos del HRA se descargan de GitHub la primera vez.

El código está en `dnainvent/anatomy/` (`bodyparts3d.py` y `hra.py` leen los modelos,
`systems.py` reparte las piezas en capas, `cells.py` y `tissues.py` buscan sus células, `cards.py`
prepara las fichas y `texts/` tiene los nombres escritos a mano); el visor, en `bodyviewer/`.

---

## 🙏 Créditos y datos

- **Datos de proteínas:** AlphaFold DB, licencia CC-BY 4.0 (Jumper et al. 2021, *Nature*; Varadi et al. 2024, *NAR*).
- **Datos de genes:** NCBI Gene, RefSeq y ClinVar (dominio público). Los nombres de las enfermedades vienen de ClinVar, en inglés; los de los genes de serie están traducidos a mano.
- **Bandas de los cromosomas (cariotipo):** UCSC Genome Browser, tabla `cytoBandIdeo` de GRCh38/hg38.
- **Herencia, frecuencia y edad de inicio de las enfermedades:** Orphanet / Orphadata, licencia CC BY 4.0.
- **Textos de los genes de serie** («¿Sabías que…?», «por qué funciona»): propios, escritos a partir de las fuentes que se citan en cada ficha.
- **Fármacos:** ChEMBL, licencia CC BY-SA 3.0 (Zdrazil et al. 2024, *NAR*). **Proteínas de cada gen:** UniProt, CC BY 4.0. **Estructuras con fármacos:** RCSB PDB (dominio público).
- **Modelo de la doble hélice:** inspirado en la idea de [codegiovanni/DNA_helix](https://github.com/codegiovanni/DNA_helix) (hélice paramétrica girada con una matriz de rotación). El código es propio y usa las medidas reales del ADN B.
- **Cuerpo humano:** BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International. Hombre y mujer del HRA: Human Reference Atlas, 3D Reference Organ Set v1.10 (HuBMAP), CC BY 4.0, a partir del Visible Human Project (National Library of Medicine). Células y genes: Human Reference Atlas, tablas ASCT+B v2.5 (HuBMAP; Börner et al. 2021, *Nature Cell Biology*), CC BY 4.0; Uberon (CC BY 3.0) y Cell Ontology (CC BY 4.0). Las células típicas de cada tejido son una tabla propia a partir de la Cell Ontology y el Human Protein Atlas.
- **Química de la célula:** glucosa, colesterol y grupo hemo del Chemical Component Dictionary del wwPDB (GLC, CLR y HEM, coordenadas ideales, CC0); cadena alfa de la hemoglobina humana de la entrada [PDB 2HHB](https://www.rcsb.org/structure/2HHB) (Fermi, Perutz et al. 1984, *J. Mol. Biol.*; CC0). Los prepara `tools/build_cell_molecules.py`. Textos propios, a partir de las fuentes citadas en cada ficha.
- **Qué le pasa a una célula:** predicciones precalculadas con [CellGemma](https://huggingface.co/google/cellgemma-e4b) (`google/cellgemma-e4b`, Google DeepMind, Apache 2.0), a partir de Tahoe-100M, Nadig & Replogle Perturb-seq (K562), CZ CELLxGENE y el Human Cell Atlas. Están guardadas en `dnainvent/data/cellgemma.json` con su fecha; es una simulación de un modelo de IA, no un resultado de laboratorio ni consejo médico, y sus propios autores prohíben usarlo para diagnosticar o tomar decisiones médicas.
- **Microscopio 3D:** viene del proyecto *Microscopio de ADN* (DNAmicroscope) y comparte física y renderizado con el visor de **AtomicWorld**.

---

<p align="center">
  Hecho con 🧬 y curiosidad por <a href="https://relativedevelopers.com/">Relative Developers</a> ·
  Aplicaciones gratuitas para explorar la ciencia
</p>