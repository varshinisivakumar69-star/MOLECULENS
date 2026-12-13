
import streamlit as st
import requests
from urllib.parse import quote
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw, Lipinski, AllChem
import json
import uuid
import streamlit.components.v1 as components
st.set_page_config(
    page_title="MOLECULENS",
    page_icon="🧪",
    layout="wide"
)

st.title("🧪 MOLECULENS")
st.subheader("Every molecule has a story. Discover it in one click.")

st.write(
    "Explore chemical properties and compare molecules "
    "using data from PubChem."
)


# --------------------------------------------------
# FUNCTION: Retrieve compound information from PubChem
# --------------------------------------------------

@st.cache_data(ttl=3600)
def get_compound(compound_name):

    name = quote(compound_name.strip(), safe="")

    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"
        f"compound/name/{name}/property/"
        "MolecularFormula,MolecularWeight,CanonicalSMILES,"
        "IUPACName,XLogP,TPSA,HBondDonorCount,"
        "HBondAcceptorCount/JSON"
    )

    response = requests.get(url, timeout=20)
    response.raise_for_status()

    data = response.json()

    properties = data["PropertyTable"]["Properties"][0]

    smiles = properties.get("ConnectivitySMILES")
    if not smiles:
        smiles = properties.get("CanonicalSMILES")

    molecule = Chem.MolFromSmiles(smiles)

    if molecule is None:
        raise ValueError("Molecular structure could not be read.")

    return properties, molecule


# --------------------------------------------------
# FUNCTION: Display chemical properties
# --------------------------------------------------

def show_properties(properties):

    st.write("**Molecular Formula:**",
             properties.get("MolecularFormula", "N/A"))

    st.write("**Molecular Weight:**",
             properties.get("MolecularWeight", "N/A"),
             "g/mol")

    st.write("**IUPAC Name:**",
             properties.get("IUPACName", "N/A"))

    st.write("**XLogP:**",
             properties.get("XLogP", "N/A"))

    st.write("**TPSA:**",
             properties.get("TPSA", "N/A"),
             "Å²")

    st.write("**H-bond donors:**",
             properties.get("HBondDonorCount", "N/A"))

    st.write("**H-bond acceptors:**",
             properties.get("HBondAcceptorCount", "N/A"))

def show_3d(molecule, title="3D Molecular Structure"):

    # Add hydrogen atoms
    mol = Chem.AddHs(Chem.Mol(molecule))

    # Generate 3D coordinates
    params = AllChem.ETKDGv3()
    params.randomSeed = 42

    result = AllChem.EmbedMolecule(mol, params)

    if result == -1:
        st.error("Could not generate 3D structure.")
        return

    # Optimize the 3D geometry
    AllChem.MMFFOptimizeMolecule(mol)

    # Convert molecule into 3D MOL format
    mol_block = Chem.MolToMolBlock(mol)

    # Unique viewer ID
    viewer_id = "viewer_" + uuid.uuid4().hex

    # Create interactive 3D viewer
    html = f"""
    <div id="{viewer_id}" style="width:100%; height:400px;"></div>

    <script src="https://3Dmol.org/build/3Dmol-min.js"></script>

    <script>
        const molData = {json.dumps(mol_block)};

        const element = document.getElementById("{viewer_id}");

        const viewer = $3Dmol.createViewer(
            element,
            {{backgroundColor: "white"}}
        );

        viewer.addModel(molData, "mol");

        viewer.setStyle(
            {{}},
            {{
                stick: {{radius: 0.15}},
                sphere: {{scale: 0.25}}
            }}
        );

        viewer.zoomTo();
        viewer.render();
    </script>
    """

    st.markdown(f"### {title}")

    components.html(
        html,
        height=420,
        scrolling=False
    )



# --------------------------------------------------
# FEATURE 1: DISCOVER MOLECULE
# --------------------------------------------------

st.markdown("---")
st.header("🔍 Discover Molecule")

compound_name = st.text_input(
    "Enter compound name",
    placeholder="Example: Aspirin",
    key="discover_name"
)

if st.button("Discover Molecule"):

    if not compound_name.strip():
        st.warning("Please enter a compound name.")

    else:
        try:
            with st.spinner("Searching PubChem..."):

                properties, molecule = get_compound(compound_name)

            st.success(
                f"Information found for {compound_name.title()}"
            )

            col1, col2 = st.columns(2)

            with col1:
                show_3d(molecule, "Interactive 3D Structure")
            with col2:
                st.subheader("Chemical Information")
                show_properties(properties)

            st.subheader("Drug-likeness Screening")

            mw = Descriptors.MolWt(molecule)
            logp = Descriptors.MolLogP(molecule)
            donors = Lipinski.NumHDonors(molecule)
            acceptors = Lipinski.NumHAcceptors(molecule)

            checks = [
                mw <= 500,
                logp <= 5,
                donors <= 5,
                acceptors <= 10
            ]

            score = sum(checks)

            st.metric("Lipinski Rule of Five", f"{score}/4 criteria")

            st.caption(
                "This is a preliminary drug-likeness screen, "
                "not proof of drug activity or safety."
            )

        except requests.exceptions.HTTPError:
            st.error("Compound not found in PubChem.")

        except requests.exceptions.RequestException:
            st.error("Internet or PubChem connection error.")

        except Exception as error:
            st.error(f"Error: {error}")


# --------------------------------------------------
# FEATURE 2: COMPARE MOLECULES
# --------------------------------------------------

st.markdown("---")
st.header("⚖️ Compare Molecules")

st.write(
    "Enter two compounds to compare their molecular "
    "properties and structures."
)

col1, col2 = st.columns(2)

with col1:
    compound_a = st.text_input(
        "First compound",
        placeholder="Example: Aspirin",
        key="compound_a"
    )

with col2:
    compound_b = st.text_input(
        "Second compound",
        placeholder="Example: Paracetamol",
        key="compound_b"
    )

if st.button("Compare Compounds"):

    if not compound_a.strip() or not compound_b.strip():
        st.warning("Please enter both compound names.")

    else:
        try:
            with st.spinner("Analyzing both molecules..."):

                props_a, mol_a = get_compound(compound_a)
                props_b, mol_b = get_compound(compound_b)

            st.success("Comparison completed!")

            # Display molecular structures

            col1, col2 = st.columns(2)

            with col1:
                st.subheader(compound_a.title())
                show_3d(mol_a, "Molecule A - 3D Structure")

            with col2:
                st.subheader(compound_b.title())
                show_3d(mol_b, "Molecule B - 3D Structure")

            # Calculate molecular properties

            values_a = {
                "Molecular Weight": Descriptors.MolWt(mol_a),
                "XLogP": Descriptors.MolLogP(mol_a),
                "TPSA": Descriptors.TPSA(mol_a),
                "H-bond donors": Lipinski.NumHDonors(mol_a),
                "H-bond acceptors": Lipinski.NumHAcceptors(mol_a)
            }

            values_b = {
                "Molecular Weight": Descriptors.MolWt(mol_b),
                "XLogP": Descriptors.MolLogP(mol_b),
                "TPSA": Descriptors.TPSA(mol_b),
                "H-bond donors": Lipinski.NumHDonors(mol_b),
                "H-bond acceptors": Lipinski.NumHAcceptors(mol_b)
            }

            # Comparison table

            st.subheader("📊 Property Comparison")

            st.table({
                "Property": list(values_a.keys()),
                compound_a.title(): [
                    round(v, 2) for v in values_a.values()
                ],
                compound_b.title(): [
                    round(v, 2) for v in values_b.values()
                ]
            })

            # Chemical insights

            st.subheader("💡 Chemical Insights")

            for prop in values_a:

                a = values_a[prop]
                b = values_b[prop]

                if a > b:
                    result = compound_a.title()

                elif b > a:
                    result = compound_b.title()

                else:
                    result = "Both are equal"

                st.write(
                    f"**{prop}:** {result} has the higher value."
                    if a != b
                    else f"**{prop}:** Both have the same value."
                )

            st.caption(
                "Comparison values are calculated using RDKit. "
                "They may differ slightly from PubChem values."
            )

        except requests.exceptions.HTTPError:
            st.error(
                "One or both compounds were not found in PubChem. "
                "Check the spelling."
            )

        except requests.exceptions.RequestException:
            st.error("Internet or PubChem connection error.")

        except Exception as error:
            st.error(f"Error: {error}")


st.markdown("---")
st.caption("MOLECULENS | Chemical information powered by PubChem and RDKit")
