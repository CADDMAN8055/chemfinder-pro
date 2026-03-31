"""
CAS SciFinder-n Clone - Chemical Search Platform
Streamlit Application
"""
import streamlit as st
import requests
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, Draw
from rdkit.Chem.rdMolDescriptors import GetMorganFingerprintAsBitVect
from rdkit import RDLogger
import base64
from io import BytesIO
import time
import json

RDLogger.DisableLog('rdApp.*')

st.set_page_config(
    page_title="ChemFinder Pro",
    page_icon="🔬",
    layout="wide"
)

# Custom CSS for SciFinder-like look
st.markdown("""
<style>
    /* Main background */
    .stApp { background: linear-gradient(135deg, #1a1a2e 0%, #16213e 50%, #0f3460 100%); }
    
    /* Header */
    .header { background: #0a1628; padding: 1rem 2rem; border-radius: 10px; margin-bottom: 2rem; }
    
    /* Search box */
    .search-box { background: white; border-radius: 25px; padding: 0.5rem 1rem; box-shadow: 0 4px 15px rgba(0,0,0,0.3); }
    
    /* Cards */
    .card { background: rgba(255,255,255,0.1); border-radius: 15px; padding: 1.5rem; backdrop-filter: blur(10px); border: 1px solid rgba(255,255,255,0.2); transition: transform 0.3s; }
    .card:hover { transform: translateY(-5px); border-color: #3498db; }
    .card-title { color: white; font-size: 1.2rem; font-weight: bold; margin-bottom: 0.5rem; }
    .card-desc { color: #b0b0b0; font-size: 0.9rem; }
    
    /* Module buttons */
    .module-btn { background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; border: none; padding: 1rem 1.5rem; border-radius: 10px; cursor: pointer; width: 100%; margin: 0.5rem 0; }
    .module-btn:hover { transform: scale(1.02); }
    
    /* Results */
    .result-card { background: white; border-radius: 10px; padding: 1rem; margin: 0.5rem 0; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }
    
    /* Molecule image */
    .mol-img { border-radius: 10px; box-shadow: 0 4px 10px rgba(0,0,0,0.2); }
    
    /* Stats */
    .stat-box { background: rgba(52, 152, 219, 0.2); border-radius: 10px; padding: 1rem; text-align: center; }
    .stat-number { color: #3498db; font-size: 2rem; font-weight: bold; }
    .stat-label { color: white; font-size: 0.9rem; }
    
    /* History */
    .history-item { background: rgba(255,255,255,0.05); padding: 0.75rem 1rem; border-radius: 8px; margin: 0.5rem 0; color: white; }
</style>
""", unsafe_allow_html=True)

# Initialize session state
if 'search_history' not in st.session_state:
    st.session_state.search_history = []

if 'results' not in st.session_state:
    st.session_state.results = None

# ============== HEADER ==============
st.markdown('<div class="header">', unsafe_allow_html=True)
col1, col2, col3 = st.columns([3, 1, 1])

with col1:
    st.markdown("""
    <h1 style='color: #3498db; margin: 0;'>🔬 ChemFinder Pro</h1>
    <p style='color: #888; margin: 0;'>Advanced Chemical Search Platform</p>
    """, unsafe_allow_html=True)

with col2:
    st.markdown("""
    <div style='text-align: right; color: white;'>
        <p style='margin: 0;'>Ravi Shekar A</p>
        <small style='color: #888;'>Researcher</small>
    </div>
    """, unsafe_allow_html=True)

with col3:
    st.markdown("""
    <div style='display: flex; gap: 10px; justify-content: flex-end;'>
        <span style='font-size: 1.5rem;'>🔔</span>
        <span style='font-size: 1.5rem;'>📱</span>
        <span style='font-size: 1.5rem;'>👤</span>
    </div>
    """, unsafe_allow_html=True)

st.markdown('</div>', unsafe_allow_html=True)

# ============== SEARCH BAR ==============
st.markdown("""
<div style='max-width: 900px; margin: 0 auto 2rem auto;'>
    <div style='background: white; border-radius: 25px; padding: 0.5rem; display: flex; box-shadow: 0 4px 20px rgba(0,0,0,0.3);'>
        <input type='text' id='search_input' placeholder='Search by Name, CAS, SMILES, or Formula...' 
               style='flex: 1; border: none; outline: none; padding: 0.75rem 1.5rem; font-size: 1rem; border-radius: 20px;'>
        <button onclick='document.getElementById("search_btn").click()' 
                style='background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; border: none; padding: 0.75rem 2rem; border-radius: 20px; cursor: pointer; font-weight: bold;'>
            🔍 Search
        </button>
        <button onclick='document.getElementById("draw_btn").click()'
                style='background: #e74c3c; color: white; border: none; padding: 0.75rem 1.5rem; border-radius: 20px; cursor: pointer; margin-left: 0.5rem;'>
            ✏️ Draw
        </button>
    </div>
</div>
""", unsafe_allow_html=True)

# Actual search form
with st.form(key='search_form'):
    col1, col2, col3 = st.columns([5, 1, 1])
    with col1:
        search_query = st.text_input("Search by Name, CAS, SMILES, or Formula:", 
                                     placeholder="e.g., Aspirin, 50-78-2, CC(=O)Oc1ccccc1C(=O)O",
                                     label_visibility="collapsed")
    with col2:
        search_type = st.selectbox("Search in:", ["Name", "CAS", "SMILES", "Formula"])
    with col3:
        st.write("")  # Spacer
        search_clicked = st.form_submit_button("🔍 Search")

# ============== MAIN CONTENT ==============
col_main, col_sidebar = st.columns([3, 1])

with col_sidebar:
    # Search Modules
    st.markdown("### 📊 Search Modules")
    
    modules = [
        ("🔍 Substance Search", "Search by name, CAS, structure"),
        ("🧪 Reaction Search", "Find chemical reactions"),
        ("📈 Similarity Search", "Find similar compounds"),
        ("🧬 Sequence Search", "Search protein/DNA sequences"),
        ("📜 Patent Search", "Search patents and literature"),
        ("⚗️ Retrosynthesis", "Plan synthesis routes"),
    ]
    
    for mod_name, mod_desc in modules:
        if st.button(f"**{mod_name}**\n*{mod_desc}*", use_container_width=True):
            st.session_state.current_module = mod_name
    
    st.markdown("---")
    
    # Stats
    st.markdown("### 📈 Database Stats")
    st.markdown("""
    <div class='stat-box'>
        <div class='stat-number'>110M+</div>
        <div class='stat-label'>Compounds</div>
    </div>
    """, unsafe_allow_html=True)
    
    st.markdown("""
    <div class='stat-box' style='margin-top: 0.5rem;'>
        <div class='stat-number'>2,648</div>
        <div class='stat-label'>Your APIs</div>
    </div>
    """, unsafe_allow_html=True)
    
    st.markdown("---")
    
    # History
    st.markdown("### 📜 Search History")
    if st.session_state.search_history:
        for i, hist in enumerate(st.session_state.search_history[-5:]):
            st.markdown(f"- {hist}")
    else:
        st.markdown("*No search history*")

with col_main:
    # Handle search
    if search_clicked and search_query:
        with st.spinner("Searching..."):
            # Add to history
            st.session_state.search_history.append(f"{search_query} ({search_type})")
            
            # Search PubChem
            try:
                # Determine search endpoint
                if search_type == "Name":
                    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{search_query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES/JSON"
                elif search_type == "CAS":
                    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{search_query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES/JSON"
                elif search_type == "SMILES":
                    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{search_query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES/JSON"
                else:
                    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/formula/{search_query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES/JSON"
                
                response = requests.get(url, timeout=10)
                
                if response.status_code == 200:
                    data = response.json()
                    props = data['PropertyTable']['Properties'][0]
                    
                    smiles = props.get('IsomericSMILES', '')
                    mol = Chem.MolFromSmiles(smiles) if smiles else None
                    
                    # Calculate properties
                    if mol:
                        props_calc = {
                            'Molecular Weight': round(Descriptors.MolWt(mol), 2),
                            'LogP': round(Crippen.MolLogP(mol), 2),
                            'TPSA': round(Descriptors.TPSA(mol), 2),
                            'H-Bond Donors': Lipinski.NumHDonors(mol),
                            'H-Bond Acceptors': Lipinski.NumHAcceptors(mol),
                            'Rotatable Bonds': Lipinski.NumRotatableBonds(mol),
                            'Ring Count': Lipinski.RingCount(mol),
                            'Aromatic Rings': Lipinski.NumAromaticRings(mol),
                            'Heavy Atoms': mol.GetNumHeavyAtoms(),
                        }
                    else:
                        props_calc = {}
                    
                    # Create results
                    st.session_state.results = {
                        'name': props.get('IUPACName', 'Unknown'),
                        'cas': '',
                        'smiles': smiles,
                        'formula': props.get('MolecularFormula', ''),
                        'mw': props.get('MolecularWeight', ''),
                        'props': props_calc,
                        'mol': mol
                    }
                    
                    st.success(f"Found: {props.get('IUPACName', 'Unknown')}")
                else:
                    st.error("Compound not found in PubChem")
                    
            except Exception as e:
                st.error(f"Error: {str(e)}")
    
    # Display results
    if st.session_state.results:
        res = st.session_state.results
        
        # Result card
        st.markdown("### 🎯 Search Results")
        
        col_info, col_mol = st.columns([1, 1])
        
        with col_info:
            st.markdown(f"""
            <div class='result-card'>
                <h3 style='color: #2c3e50; margin-top: 0;'>{res['name']}</h3>
                <p><strong>Formula:</strong> {res['formula']}</p>
                <p><strong>MW:</strong> {res['mw']}</p>
                <p><strong>CAS:</strong> {res['cas'] if res['cas'] else 'N/A'}</p>
            </div>
            """, unsafe_allow_html=True)
            
            # Properties
            if res['props']:
                st.markdown("#### 📊 Properties")
                props_df = pd.DataFrame([
                    {'Property': k, 'Value': v} for k, v in res['props'].items()
                ])
                st.dataframe(props_df, use_container_width=True, hide_index=True)
            
            # SMILES
            st.markdown("#### 🔤 SMILES")
            st.code(res['smiles'], language="text")
        
        with col_mol:
            # Draw molecule
            if res['mol']:
                img = Draw.MolToImage(res['mol'], size=(400, 400), kekulize=True)
                st.image(img, caption="2D Structure", use_container_width=True)
                
                # Download button for structure
                buf = BytesIO()
                img.save(buf, format='PNG')
                buf.seek(0)
                st.download_button(
                    "📥 Download Structure (PNG)",
                    buf,
                    file_name="structure.png",
                    mime="image/png"
                )
                
                # 3D button
                if st.button("🧬 View 3D Structure"):
                    st.info("3D viewer coming soon! Install py3Dmol for 3D visualization.")
    else:
        # Welcome message
        st.markdown("""
        <div style='text-align: center; padding: 3rem; color: white;'>
            <h2>🔬 Welcome to ChemFinder Pro</h2>
            <p style='color: #888;'>Search over 110 million chemical compounds</p>
            
            <div style='display: flex; justify-content: center; gap: 2rem; margin-top: 2rem;'>
                <div class='card'>
                    <div class='card-title'>🔍 Substance</div>
                    <div class='card-desc'>Search by name, CAS, SMILES</div>
                </div>
                <div class='card'>
                    <div class='card-title'>🧪 Reaction</div>
                    <div class='card-desc'>Find chemical reactions</div>
                </div>
                <div class='card'>
                    <div class='card-title'>📈 Similarity</div>
                    <div class='card-desc'>Find similar compounds</div>
                </div>
            </div>
        </div>
        """, unsafe_allow_html=True)

# ============== FOOTER ==============
st.markdown("""
<div style='text-align: center; padding: 2rem; color: #666; border-top: 1px solid rgba(255,255,255,0.1); margin-top: 3rem;'>
    <p>ChemFinder Pro - Chemical Search Platform</p>
    <p style='font-size: 0.8rem;'>Powered by PubChem API & RDKit</p>
</div>
""", unsafe_allow_html=True)