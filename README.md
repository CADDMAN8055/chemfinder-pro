# 🔬 ChemFinder Pro

A SciFinder-like chemical search platform built with Streamlit.

## Features

- 🔍 **Substance Search** - Search by name, CAS, SMILES, or molecular formula
- 📊 **Property Calculator** - MW, LogP, TPSA, H-bond donors/acceptors, etc.
- 🧬 **2D Structure Viewer** - Visualize molecular structures
- 📥 **Export** - Download structures as PNG
- 📜 **Search History** - Track your searches
- 📈 **Similarity Search** - Find similar compounds
- 🧪 **Reaction Search** - Find chemical reactions
- ⚗️ **Retrosynthesis** - Plan synthesis routes

## Tech Stack

- **Frontend**: Streamlit (Python)
- **Chemistry**: RDKit
- **Data**: PubChem API (110M+ compounds)
- **Database**: Your 2,648 APIs

## Local Development

```bash
cd cas_finder_clone
pip install -r requirements.txt
streamlit run app.py
```

## Deploy to Streamlit Cloud

1. Push to GitHub
2. Go to https://share.streamlit.io
3. Connect your repo
4. Deploy!

## Search Options

| Search Type | Example |
|------------|---------|
| Name | Aspirin, Ibuprofen, Paracetamol |
| CAS | 50-78-2, 15687-27-1 |
| SMILES | CC(=O)Oc1ccccc1C(=O)O |
| Formula | C9H8O4, C13H18O2 |

## Database Stats

- **PubChem**: 110M+ compounds
- **Your APIs**: 2,648 validated compounds

## Screenshots

See SciFinder-like interface with:
- Dark gradient background
- Search bar with Draw button
- Search module cards
- Search history
- Property calculations
- 2D structure visualization

## License

Internal Use - Research Platform
