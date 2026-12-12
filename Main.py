from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components
from rdkit import Chem
from rdkit.Chem import AllChem, Draw

# =====================================================================
# SZKIELET STRONY: jedna długa strona z sekcjami.
# Miejsca na teksty są oznaczone szarymi ramkami "Miejsce na ..." -
# wystarczy podmienić tekst w wywołaniach miejsce("...") albo zastąpić je
# zwykłym st.markdown("...").
# =====================================================================

st.set_page_config(page_title="Baza emiterów TADF", layout="wide")

PLIK_BAZY = Path(__file__).parent / "Baza_Streamlit_Ready.csv"
PELNA_BIBLIOTEKA = 13500   # liczba związków w pełnej bibliotece (z notatek)

# ----------------------------- STYL (biel i czerń) --------------------
TLO = "#FFFFFF"
PALETA = ["#000000", "#4d4d4d", "#808080", "#a9a9a9", "#d0d0d0"]   # kolory kategorii na wykresach

st.markdown(
    """
<style>
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;700&display=swap');

.block-container { max-width: 1150px; padding-top: 3rem; padding-bottom: 5rem; }

h1, h2, h3, h4, p, label, li, .stMarkdown, [data-testid="stCaptionContainer"] {
    font-family: 'IBM Plex Sans', sans-serif;
}
h1 { font-size: 3.2rem; font-weight: 700; letter-spacing: -0.03em; line-height: 1.1;
     border-bottom: 6px solid #000000; padding-bottom: 0.8rem; margin-bottom: 1rem; }
h2 { font-size: 1.9rem; font-weight: 700; letter-spacing: -0.02em; margin-top: 0.5rem; }
h3 { font-size: 1.25rem; font-weight: 500; }

.miejsce { border: 1.5px dashed #8c8c8c; border-radius: 4px; padding: 1rem 1.3rem;
           background: #f2f2f2; color: #4d4d4d; margin: 0.5rem 0 1.2rem 0;
           font-family: 'IBM Plex Sans', sans-serif; }
.miejsce-wykres { min-height: 220px; display: flex; align-items: center; justify-content: center;
                  text-align: center; }

[data-testid="stMetric"] { background: #f2f2f2; border-radius: 4px; padding: 0.9rem 1.1rem; }
[data-testid="stMetricValue"] { font-weight: 700; }

hr { border-color: #d4d4d4 !important; margin: 2.5rem 0 1.5rem 0 !important; }
</style>
""",
    unsafe_allow_html=True,
)

# ----------------------------- SŁOWNIKI OPISÓW ------------------------
PODSTAWNIKI = {"1": "-CH3", "2": "-F", "3": "-Cl", "4": "-Br", "5": "-I"}
OPIS_DONOR = {"D1": "DMAC", "D2": "CBZ (karbazol)", "D3": "TPA"}
OPIS_DM = {
    "DM1": "pozycje przy moście",
    "DM2": "pozycje środkowe",
    "DM3": "pozycje przy azocie",
}
OPIS_LM = {
    "LM1": "1 podstawnik, strona donora",
    "LM2": "1 podstawnik, strona akceptora",
    "LM3": "2 podstawniki, strona donora",
    "LM4": "2 podstawniki, strona akceptora",
}
OPIS_AKCEPTOR = {"A1": "difenylotriazyna (TRZ)"}
OPIS_AM = {"AM1": "pozycje orto", "AM2": "pozycje meta", "AM3": "pozycje para"}

OPIS_DESKRYPTOROW = {
    "Hal": "liczba atomów halogenów",
    "MolWt": "masa molowa [g/mol]",
    "HAC": "liczba atomów ciężkich",
    "HA_MolWt": "masa atomów ciężkich [g/mol]",
    "ASA": "powierzchnia cząsteczki (Labute ASA)",
    "Val": "indeks connectivity Chi1v",
    "ASF": "asferyczność (z geometrii 3D)",
}
GRUPY = ["Donor", "Mod_Donor", "Sub_Donor", "Mod_Linker", "Sub_Linker", "Mod_Akceptor", "Sub_Akceptor"]

# Fragmenty bazowe (SMILES z Donory.py, Linker.py, Akceptor.py)
FRAGMENTY = {
    "D1 – DMAC": "CC2(C)C=3C=CC=CC=3NC1=CC=CC=C12",
    "D2 – CBZ": "C1=CC=C3C(=C1)NC=2C=CC=CC3=2",
    "D3 – TPA": "C1=CC=C(C=C1)NC2=CC=CC=C2",
    "L1 – linker": "[*:1]C1=CC=C([*:2])C=C1",
    "A1 – TRZ": "[*:2]C1=NC(=NC(=N1)C2=CC=CC=C2)C3=CC=CC=C3",
}

SEKCJE = [
    ("o-projekcie", "O projekcie"),
    ("oznaczenia", "Oznaczenia"),
    ("budowa-bazy", "Jak powstała baza"),
    ("deskryptory", "Deskryptory"),
    ("fingerprinty", "Fingerprinty"),
    ("przegladarka", "Przeglądarka związków"),
    ("dft", "Wyniki DFT"),
]


# ----------------------------- FUNKCJE POMOCNICZE ---------------------
def miejsce(tekst):
    """Szara ramka-zaślepka na tekst do uzupełnienia."""
    st.markdown(f'<div class="miejsce">{tekst}</div>', unsafe_allow_html=True)


def miejsce_wykres(tekst):
    """Większa zaślepka na wykres, który zostanie dodany później."""
    st.markdown(f'<div class="miejsce miejsce-wykres">{tekst}</div>', unsafe_allow_html=True)


def sekcja(kotwica, nazwa):
    st.divider()
    st.header(nazwa, anchor=kotwica)


def opis_podstawnika(kod):
    """DR1 -> 'DR1 (-CH3)' itd."""
    return f"{kod} ({PODSTAWNIKI.get(kod[-1], '?')})"


def znaczenie_kodu(kod):
    for slownik in (OPIS_DONOR, OPIS_DM, OPIS_LM, OPIS_AKCEPTOR, OPIS_AM):
        if kod in slownik:
            return slownik[kod]
    if len(kod) == 3 and kod[1] == "R":
        return f"podstawnik {PODSTAWNIKI.get(kod[-1], '?')}"
    return ""


def styl(wykres):
    """Wspólny, czarno-biały styl wykresów Altair."""
    return (
        wykres.configure(background=TLO)
        .configure_view(strokeWidth=0)
        .configure_axis(labelColor="#000000", titleColor="#000000", gridColor="#e6e6e6", domainColor="#000000")
        .configure_legend(labelColor="#000000", titleColor="#000000")
    )


def kolor_grupy(grupa):
    if grupa == "brak":
        return alt.value("#000000")
    return alt.Color(f"{grupa}:N", scale=alt.Scale(range=PALETA))


@st.cache_data
def wczytaj_dane():
    return pd.read_csv(PLIK_BAZY)


@st.cache_data
def rysuj_fragment(smiles):
    mol = Chem.MolFromSmiles(smiles)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomMapNum(0)      # kotwice rysujemy jako zwykłe "*"
    return Draw.MolToImage(mol, size=(320, 260))


@st.cache_data
def obraz_2d(smiles, rozmiar=(600, 450)):
    return Draw.MolToImage(Chem.MolFromSmiles(smiles), size=rozmiar)


@st.cache_data(show_spinner="Liczę geometrię 3D...")
def geometria_xyz(smiles):
    """Wstępna geometria 3D (ETKDG + MMFF) policzona na żądanie ze SMILES-a."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) < 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) < 0:
            return None
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return Chem.MolToXYZBlock(mol)


def widok_3d(xyz, wysokosc=450):
    """Interaktywny podgląd 3D (biblioteka 3Dmol.js ładowana z internetu)."""
    html = f"""
    <div id="viewer" style="width:100%;height:{wysokosc}px;position:relative;"></div>
    <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
    <script>
      let v = $3Dmol.createViewer("viewer", {{backgroundColor: "white"}});
      v.addModel(`{xyz}`, "xyz");
      v.setStyle({{}}, {{stick: {{radius: 0.15}}, sphere: {{scale: 0.25}}}});
      v.zoomTo();
      v.render();
    </script>
    """
    components.html(html, height=wysokosc + 10)


df = wczytaj_dane()
DESKRYPTORY = [d for d in OPIS_DESKRYPTOROW if d in df.columns]

# ----------------------------- NAWIGACJA (panel boczny) ---------------
st.sidebar.header("Spis treści")
for kotwica, nazwa in SEKCJE:
    st.sidebar.markdown(f"[{nazwa}](#{kotwica})")

# =====================================================================
# NAGŁÓWEK
# =====================================================================
st.title("Tutaj wstawić tytuł projektu")
miejsce("Tutaj wstawić podtytuł: jedno lub dwa zdania o tym, czego dotyczy projekt.")

k1, k2, k3, k4 = st.columns(4)
k1.metric("Związki w pełnej bibliotece", f"{PELNA_BIBLIOTEKA:,}".replace(",", " "))
k2.metric("Związki w zbiorze do obliczeń", len(df))
k3.metric("Deskryptory", len(DESKRYPTORY))
k4.metric("Typy donora", df["Donor"].nunique())

# =====================================================================
# O PROJEKCIE
# =====================================================================
sekcja(*SEKCJE[0])
miejsce("Miejsce na opis projektu: czym jest TADF, ΔE_ST, SOC i rISC oraz jaki jest cel screeningu.")

# =====================================================================
# OZNACZENIA (INPUT)
# =====================================================================
sekcja(*SEKCJE[1])
miejsce("Miejsce na krótkie objaśnienie oznaczeń: donor, linker, akceptor, modyfikacje i podstawniki.")

lewa, prawa = st.columns(2)

with lewa:
    st.subheader("Schemat nazwy związku")
    przyklad = "D1_DM1_DR1_LM1_LR1_A1_AM1_AR1"
    role = [
        "Typ donora", "Modyfikacja donora", "Podstawnik donora",
        "Modyfikacja linkera", "Podstawnik linkera",
        "Typ akceptora", "Modyfikacja akceptora", "Podstawnik akceptora",
    ]
    czesci = przyklad.split("_")
    # zip skleja wiersze parami, więc różna liczba ról i części nazwy nie wywoła już błędu
    tabela_nazwy = pd.DataFrame(
        [
            {"Część nazwy": r, "Kod": c, "Przykładowe znaczenie": znaczenie_kodu(c)}
            for r, c in zip(role, czesci)
        ]
    )
    st.code(przyklad, language=None)
    st.dataframe(tabela_nazwy, hide_index=True)

with prawa:
    st.subheader("Podstawniki")
    tabela_sub = pd.DataFrame(
        {
            "Kod w nazwie": [f"DR{k} / LR{k} / AR{k}" for k in PODSTAWNIKI],
            "Podstawnik": list(PODSTAWNIKI.values()),
        }
    )
    st.dataframe(tabela_sub, hide_index=True)

    st.subheader("Modyfikacje")
    tabela_mod = pd.DataFrame(
        [{"Kod": k, "Opis": v} for slownik in (OPIS_DM, OPIS_LM, OPIS_AM) for k, v in slownik.items()]
    )
    st.dataframe(tabela_mod, hide_index=True)

st.subheader("Fragmenty bazowe")
kolumny_fragmentow = st.columns(len(FRAGMENTY))
for kol, (nazwa, smiles) in zip(kolumny_fragmentow, FRAGMENTY.items()):
    kol.image(rysuj_fragment(smiles), caption=nazwa)
miejsce("Miejsce na komentarz do fragmentów (gwiazdka * oznacza miejsce połączenia fragmentów).")

# =====================================================================
# JAK POWSTAŁA BAZA
# =====================================================================
sekcja(*SEKCJE[2])
miejsce("Miejsce na opis: składanie fragmentów po kotwicach, kontrola poprawności i odsiewanie podobnych związków.")

kroki = st.columns(4)
opisy_krokow = [
    "Krok 1: fragmenty",
    "Krok 2: składanie",
    "Krok 3: kontrola",
    "Krok 4: odsiewanie",
]
for kol, tytul in zip(kroki, opisy_krokow):
    with kol:
        with st.container(border=True):
            st.markdown(f"**{tytul}**")
            st.caption("Miejsce na 1-2 zdania.")

miejsce_wykres("Miejsce na wykres: liczba związków w zależności od progu podobieństwa Tanimoto (dane do dodania).")

# =====================================================================
# DESKRYPTORY
# =====================================================================
sekcja(*SEKCJE[3])
miejsce("Miejsce na krótki wstęp: czym są deskryptory i które wybraliśmy. Wykresy dotyczą całego zbioru.")


def opis_deskryptora(d):
    return f"{d} – {OPIS_DESKRYPTOROW[d]}"


if not DESKRYPTORY:
    st.info("W pliku bazy nie ma kolumn z deskryptorami.")
else:
    # --- histogram ---
    st.subheader("Histogram")
    h1, h2, h3 = st.columns(3)
    deskryptor = h1.selectbox("Deskryptor", DESKRYPTORY, format_func=opis_deskryptora, key="hist_desc")
    grupa = h2.selectbox("Koloruj według", ["brak"] + GRUPY, key="hist_grupa")
    liczba_binow = h3.slider("Liczba przedziałów", 5, 100, 30, key="hist_biny")

    histogram = (
        alt.Chart(df)
        .mark_bar()
        .encode(
            x=alt.X(f"{deskryptor}:Q", bin=alt.Bin(maxbins=liczba_binow), title=opis_deskryptora(deskryptor)),
            y=alt.Y("count()", title="Liczba związków"),
            color=kolor_grupy(grupa),
        )
        .properties(height=350)
    )
    st.altair_chart(styl(histogram), theme=None)
    miejsce("Miejsce na zdanie komentarza do histogramu.")

    st.dataframe(df[DESKRYPTORY].describe().T.round(3))

    # --- wykres rozrzutu ---
    st.subheader("Zależność dwóch deskryptorów")
    s1, s2, s3 = st.columns(3)
    os_x = s1.selectbox("Oś X", DESKRYPTORY, index=0, format_func=opis_deskryptora, key="os_x")
    os_y = s2.selectbox(
        "Oś Y", DESKRYPTORY, index=min(1, len(DESKRYPTORY) - 1), format_func=opis_deskryptora, key="os_y"
    )
    grupa2 = s3.selectbox("Koloruj według", ["brak"] + GRUPY, key="rozrzut_grupa")

    rozrzut = (
        alt.Chart(df)
        .mark_circle(size=45, opacity=0.7)
        .encode(
            x=alt.X(f"{os_x}:Q", scale=alt.Scale(zero=False)),
            y=alt.Y(f"{os_y}:Q", scale=alt.Scale(zero=False)),
            color=kolor_grupy(grupa2),
            tooltip=["Full_name", os_x, os_y],
        )
        .properties(height=400)
        .interactive()
    )
    st.altair_chart(styl(rozrzut), theme=None)
    miejsce("Miejsce na zdanie komentarza do wykresu rozrzutu.")

    # --- korelacje ---
    st.subheader("Korelacje (Pearson)")
    if len(df) > 2 and len(DESKRYPTORY) > 1:
        korelacje = df[DESKRYPTORY].corr().stack().reset_index()
        korelacje.columns = ["x", "y", "r"]
        mapa = (
            alt.Chart(korelacje)
            .mark_rect()
            .encode(
                x=alt.X("x:N", title=None),
                y=alt.Y("y:N", title=None),
                color=alt.Color("r:Q", scale=alt.Scale(domain=[-1, 1], scheme="greys"), legend=alt.Legend(title="r")),
            )
        )
        tekst = (
            alt.Chart(korelacje)
            .mark_text()
            .encode(
                x="x:N",
                y="y:N",
                text=alt.Text("r:Q", format=".2f"),
                color=alt.condition("datum.r > 0.4", alt.value("white"), alt.value("black")),
            )
        )
        st.altair_chart(styl((mapa + tekst).properties(height=380)), theme=None)
    miejsce("Miejsce na zdanie komentarza do korelacji.")

# =====================================================================
# FINGERPRINTY
# =====================================================================
sekcja(*SEKCJE[4])
miejsce("Miejsce na krótki wstęp: czym są fingerprinty (Morgan, promień 2, 1024 bity) i podobieństwo Tanimoto.")

fp1, fp2 = st.columns(2)
with fp1:
    miejsce_wykres("Miejsce na wykres: rozkład odległości Tanimoto między związkami.")
    miejsce("Miejsce na zdanie komentarza.")
with fp2:
    miejsce_wykres("Miejsce na wykres: bit najsilniej skorelowany z liczbą halogenów (bit 698).")
    miejsce("Miejsce na zdanie komentarza.")

miejsce_wykres("Miejsce na rysunek: najbardziej podobne i najbardziej różne pary związków.")
miejsce("Miejsce na zdanie komentarza.")

# =====================================================================
# PRZEGLĄDARKA ZWIĄZKÓW
# =====================================================================
sekcja(*SEKCJE[5])
miejsce("Miejsce na krótką instrukcję: jak wyszukiwać, filtrować i oglądać związki.")

szukaj = st.text_input("Szukaj po nazwie związku", placeholder="np. D1_DM2 albo LR4")


def filtr(kontener, etykieta, kolumna, opisy=None, podstawnik=False):
    opcje = sorted(df[kolumna].unique())
    if podstawnik:
        formatuj = opis_podstawnika
    elif opisy:
        formatuj = lambda x: f"{x} ({opisy[x]})" if x in opisy else x
    else:
        formatuj = lambda x: x
    return kontener.multiselect(etykieta, opcje, default=opcje, format_func=formatuj, key=f"filtr_{kolumna}")


with st.expander("Filtry", expanded=True):
    r1 = st.columns(3)
    r2 = st.columns(3)
    r3 = st.columns(3)
    wybrane_filtry = {
        "Donor": filtr(r1[0], "Donor", "Donor", OPIS_DONOR),
        "Mod_Donor": filtr(r1[1], "Modyfikacja donora", "Mod_Donor", OPIS_DM),
        "Sub_Donor": filtr(r1[2], "Podstawnik donora", "Sub_Donor", podstawnik=True),
        "Mod_Linker": filtr(r2[0], "Modyfikacja linkera", "Mod_Linker", OPIS_LM),
        "Sub_Linker": filtr(r2[1], "Podstawnik linkera", "Sub_Linker", podstawnik=True),
        "Mod_Akceptor": filtr(r3[0], "Modyfikacja akceptora", "Mod_Akceptor", OPIS_AM),
        "Sub_Akceptor": filtr(r3[1], "Podstawnik akceptora", "Sub_Akceptor", podstawnik=True),
    }

maska = pd.Series(True, index=df.index)
for kolumna, wartosci in wybrane_filtry.items():
    maska &= df[kolumna].isin(wartosci)
if szukaj:
    maska &= df["Full_name"].str.contains(szukaj.strip(), case=False, regex=False)

przefiltrowane = df[maska].reset_index(drop=True)
st.caption(f"Znaleziono {len(przefiltrowane)} z {len(df)} związków.")

if przefiltrowane.empty:
    st.warning("Żaden związek nie spełnia wybranych kryteriów. Zmień filtry albo frazę wyszukiwania.")
else:
    kolumny_tabeli = [
        c for c in (
            ["Full_name", "Donor", "Mod_Donor", "Sub_Donor", "Mod_Linker", "Sub_Linker",
             "Mod_Akceptor", "Sub_Akceptor", "Wzor"] + DESKRYPTORY
        ) if c in przefiltrowane.columns
    ]
    widok = przefiltrowane[kolumny_tabeli]

    tryb = st.radio("Widok", ["Tabela", "Galeria struktur"], horizontal=True)

    if tryb == "Tabela":
        st.write("Zaznacz kwadracik przy wierszu, aby zobaczyć strukturę (domyślnie pierwszy wiersz).")
        wybrane_wiersze = []
        try:
            zdarzenie = st.dataframe(
                widok, on_select="rerun", selection_mode="single-row", hide_index=True
            )
            wybrane_wiersze = zdarzenie.selection.rows
        except TypeError:
            # starsza wersja Streamlita bez zaznaczania wierszy: wybór z listy
            st.dataframe(widok, hide_index=True)
            nazwa_wybrana = st.selectbox("Wybierz cząsteczkę", widok["Full_name"].head(500))
            wybrane_wiersze = [int(widok.index[widok["Full_name"] == nazwa_wybrana][0])]
        wiersz = przefiltrowane.iloc[wybrane_wiersze[0]] if wybrane_wiersze else przefiltrowane.iloc[0]
    else:
        na_strone = 12
        liczba_stron = max(1, -(-len(przefiltrowane) // na_strone))
        strona = st.number_input("Strona", min_value=1, max_value=liczba_stron, value=1, step=1)
        fragment = przefiltrowane.iloc[(strona - 1) * na_strone: strona * na_strone]
        siatka = st.columns(4)
        for i, (_, r) in enumerate(fragment.iterrows()):
            with siatka[i % 4]:
                st.image(obraz_2d(r["SMILES"], (300, 240)), caption=r["Full_name"])
        nazwa_wybrana = st.selectbox("Wybierz związek do podglądu szczegółów", przefiltrowane["Full_name"])
        wiersz = przefiltrowane[przefiltrowane["Full_name"] == nazwa_wybrana].iloc[0]

    st.download_button(
        "Pobierz przefiltrowaną tabelę (CSV)",
        data=widok.to_csv(index=False).encode("utf-8"),
        file_name="Baza_TADF_przefiltrowana.csv",
        mime="text/csv",
    )

    st.divider()
    st.subheader(wiersz["Full_name"])
    kol_2d, kol_3d = st.columns(2)

    with kol_2d:
        st.image(obraz_2d(wiersz["SMILES"]))
        st.markdown(
            f"**Wzór:** {wiersz['Wzor']}  \n"
            f"**Masa molowa:** {wiersz['Masa_Molowa']} g/mol  \n"
            f"**SMILES:** `{wiersz['SMILES']}`"
        )

    with kol_3d:
        if st.checkbox("Pokaż strukturę 3D", value=True):
            xyz = geometria_xyz(wiersz["SMILES"])
            if xyz is None:
                st.error("Nie udało się policzyć geometrii 3D dla tej cząsteczki.")
            else:
                widok_3d(xyz)
                st.download_button(
                    "Pobierz geometrię (XYZ)",
                    data=xyz,
                    file_name=f"{wiersz['Full_name']}.xyz",
                    mime="chemical/x-xyz",
                )

# =====================================================================
# WYNIKI DFT
# =====================================================================
sekcja(*SEKCJE[6])
miejsce("Miejsce na wyniki obliczeń DFT (ΔE_ST, SOC) po zakończeniu obliczeń w ORCA.")

# =====================================================================
# STOPKA
# =====================================================================
st.divider()
st.caption("Miejsce na stopkę: autor, przedmiot, data, link do repozytorium.")
