# Gene Identification from DNA Sequence

A Flask web application that identifies genes (ORFs) from DNA sequences, translates them to protein sequences, identifies gene types, and allows downloading sequences from NCBI databases.

## Table of Contents

- [Overview](#overview)
- [Features](#features)
- [Installation](#installation)
- [Project Structure](#project-structure)
- [Application Pages](#application-pages)
- [How It Works](#how-it-works)
- [Complete Walkthrough](#complete-walkthrough)
- [API Endpoints](#api-endpoints)
- [Requirements](#requirements)
- [Troubleshooting](#troubleshooting)

## Overview

This application is designed for bioinformatics analysis, specifically for:
- Identifying potential genes (Open Reading Frames - ORFs) in DNA sequences
- Translating DNA sequences to protein sequences
- Identifying gene types based on protein characteristics
- Searching and downloading sequences from NCBI databases (nucleotide and gene databases)

## Features

1. **Gene Identification**: Identifies potential genes (ORFs) in DNA sequences by finding start codons (ATG) and stop codons (TAA, TAG, TGA)
2. **Nucleotide Position Display**: Shows the position of each nucleotide in the sequence (1-indexed)
3. **Start/Stop Position**: Displays start and stop positions for each identified gene
4. **Protein Translation**: Automatically translates DNA sequences to protein sequences
5. **Gene Type Identification**: Classifies genes based on protein characteristics (Small Protein, Membrane Protein, Cysteine-rich Protein, etc.)
6. **NCBI Database Integration**: Search and download sequences from NCBI nucleotide and gene databases
7. **Complete Sequence Display**: Shows full DNA and protein sequences for each identified gene

## Installation

### Prerequisites

- Python 3.7 or higher
- pip (Python package manager)

### Step-by-Step Installation

1. **Clone or download the project** to your local machine

2. **Navigate to the project directory**:
   ```bash
   cd /path/to/project
   ```
   Or on Windows:
   ```bash
   cd C:\path\to\project
   ```

3. **Install Python dependencies**:
   ```bash
   pip install -r requirements.txt
   ```
   
   This will install:
   - Flask 3.0.0 (web framework)
   - Biopython 1.81 (bioinformatics library)

4. **Configure NCBI Email**:
   Open `app.py` and update line 12 with your email address:
   ```python
   Entrez.email = "your.email@example.com"  # Change this to your email
   ```
   
   **Note**: NCBI requires a valid email address for API access. This is used for rate limiting and contact purposes only.

5. **Run the application**:
   ```bash
   python app.py
   ```

6. **Access the application**:
   Open your web browser and navigate to:
   ```
   http://localhost:5000
   ```

## Project Structure

```
project/
│
├── app.py                 # Main Flask application file
├── requirements.txt        # Python dependencies
├── README.md              # This file
│
└── templates/
    └── index.html         # Main web interface template
```

### File Descriptions

- **app.py**: Contains the Flask application, GeneFinder class, and all API endpoints
- **templates/index.html**: Single-page web application with all UI components
- **requirements.txt**: Lists all Python package dependencies

## Application Pages

The application is a **single-page application (SPA)** with three main sections:

### 1. DNA Sequence Input Section
- **Location**: Top section of the page
- **Purpose**: Accept DNA sequence input from users
- **Components**:
  - Text area for DNA sequence input
  - Example placeholder text (15 nucleotides)
  - "Analyze Sequence" button

### 2. Analysis Results Section
- **Location**: Middle section (appears after analysis)
- **Purpose**: Display analysis results
- **Components**:
  - Summary statistics (sequence length, number of genes found)
  - Nucleotide positions display
  - Genes table with:
    - Gene number
    - Gene type
    - Start position
    - Stop position
    - Length (base pairs)
    - Reading frame
    - Direction (forward/reverse)
    - DNA sequence preview
  - Detailed gene cards showing:
    - Complete DNA sequence
    - Complete protein sequence
    - Gene type
    - All position information

### 3. NCBI Database Search Section
- **Location**: Bottom section
- **Purpose**: Search and download sequences from NCBI databases
- **Components**:
  - Search term input field
  - Database selection dropdown (Nucleotide/Gene)
  - "Search Database" button
  - Results table with:
    - Accession number
    - Title/Name
    - Organism
    - Length
    - Download button for each result

## How It Works

### Gene Identification Algorithm

1. **Input Processing**:
   - User enters a DNA sequence
   - Sequence is validated (only A, T, G, C allowed)
   - Sequence is cleaned (removes spaces and newlines)
   - Sequence is converted to uppercase

2. **Reading Frame Analysis**:
   - The algorithm checks **all 6 reading frames**:
     - 3 forward frames (starting at positions 0, 1, 2)
     - 3 reverse complement frames (starting at positions 0, 1, 2)
   - This ensures no genes are missed regardless of orientation

3. **ORF Detection**:
   - For each reading frame:
     - Scans for start codon (ATG)
     - When found, continues scanning for stop codons (TAA, TAG, TGA)
     - When stop codon is found, records the ORF
     - Only ORFs with minimum length of 60 nucleotides (20 amino acids) are reported

4. **Protein Translation**:
   - Each identified gene is translated from DNA to protein using the standard genetic code
   - Translation uses Biopython's `Seq.translate()` method
   - Stop codons are included in the protein sequence (represented as '*')

5. **Gene Type Identification**:
   - Analyzes protein sequence characteristics:
     - Length-based classification (Small, Medium, Large, Very Large)
     - Amino acid composition:
       - Hydrophobic content → Membrane Protein (predicted)
       - Cysteine content → Cysteine-rich Protein (predicted)
     - Default classification: Protein ORF

6. **Result Compilation**:
   - All genes are sorted by start position
   - Results include:
     - Start and stop positions (1-indexed)
     - Complete DNA sequence
     - Complete protein sequence
     - Gene type
     - Reading frame and direction

### NCBI Database Integration

1. **Search Process**:
   - User enters search term (gene name, accession number, etc.)
   - Selects database (nucleotide or gene)
   - Application uses NCBI Entrez API to search
   - Results are parsed and displayed

2. **Download Process**:
   - User clicks "Download" button for a specific result
   - Application fetches the sequence from NCBI in FASTA format
   - File is downloaded to user's computer

## Complete Walkthrough

### Step 1: Starting the Application

1. Open terminal/command prompt
2. Navigate to the project directory:
   ```bash
   cd /path/to/project
   ```
   Or on Windows:
   ```bash
   cd C:\path\to\project
   ```
3. Run the Flask application:
   ```bash
   python app.py
   ```
4. You should see output like:
   ```
   * Running on http://0.0.0.0:5000
   * Debug mode: on
   ```
5. Open your web browser and go to: `http://localhost:5000`

### Step 2: Analyzing a DNA Sequence

1. **Enter DNA Sequence**:
   - In the "Enter DNA Sequence" section, type or paste a DNA sequence
   - Example sequences:
     - Short example: `ATGCGATCGATCGAT` (15 nucleotides)
     - Longer example: `ATGAAATAGATGCGATCGATCGATTAATAG` (30 nucleotides)
   - The sequence should only contain A, T, G, C (case-insensitive)

2. **Click "Analyze Sequence"**:
   - The application will process the sequence
   - You'll see "Analyzing sequence..." message
   - Results will appear in the "Analysis Results" section

3. **View Results**:
   - **Summary**: Shows sequence length and number of genes found
   - **Nucleotide Positions**: Displays first 100 positions (Position: Nucleotide)
   - **Genes Table**: Shows all identified genes with:
     - Gene number
     - Gene type (e.g., "Small Protein", "Membrane Protein (predicted)")
     - Start and stop positions
     - Length, frame, direction
     - DNA sequence preview
   - **Gene Details**: Expandable cards for each gene showing:
     - Complete DNA sequence
     - Complete protein sequence with amino acid count
     - All position information

### Step 3: Searching NCBI Database

1. **Enter Search Term**:
   - In the "Search & Download from NCBI Database" section
   - Enter a search term:
     - Gene names: `BRCA1`, `TP53`, `CFTR`, `INS`, `HBB`
     - Accession numbers: `NM_000059`, `NC_000001`
     - Organism-specific: `BRCA1 AND human[organism]`

2. **Select Database**:
   - Choose from dropdown:
     - **Nucleotide**: For DNA/RNA sequences
     - **Gene**: For gene information

3. **Click "Search Database"**:
   - Application connects to NCBI
   - Search results appear in a table
   - Shows: Accession, Title, Organism, Length

4. **Download Sequences**:
   - Click "Download" button next to any result
   - FASTA file will be downloaded to your computer
   - File name format: `{accession}.fasta`

### Example Workflow

**Scenario**: Analyzing a DNA sequence and finding related genes

1. **Analyze Your Sequence**:
   ```
   Input: ATGAAATAGATGCGATCGATCGATTAATAG
   ```
   - Click "Analyze Sequence"
   - View identified genes and their protein sequences

2. **Search for Related Genes**:
   - If you found a protein sequence, search for similar genes
   - Example: If protein starts with "M", search for "insulin" or "BRCA1"
   - Select "Gene" database
   - Click "Search Database"

3. **Download Reference Sequences**:
   - Find relevant results
   - Click "Download" to get FASTA files
   - Use these for comparison or further analysis

## API Endpoints

The application provides the following API endpoints:

### 1. `GET /`
- **Purpose**: Main page
- **Returns**: HTML template (index.html)

### 2. `POST /analyze`
- **Purpose**: Analyze DNA sequence and identify genes
- **Request Body**:
  ```json
  {
    "sequence": "ATGCGATCGATCGAT"
  }
  ```
- **Response**:
  ```json
  {
    "success": true,
    "sequence_length": 15,
    "nucleotide_positions": {"1": "A", "2": "T", ...},
    "genes": [
      {
        "start_position": 1,
        "stop_position": 12,
        "length": 12,
        "sequence": "ATGCGATCGATC",
        "protein_sequence": "MRSI",
        "protein_length": 4,
        "gene_type": "Small Protein",
        "frame": 1,
        "direction": "forward"
      }
    ],
    "total_genes": 1
  }
  ```

### 3. `POST /search_database`
- **Purpose**: Search NCBI database
- **Request Body**:
  ```json
  {
    "search_term": "BRCA1",
    "database": "gene",
    "max_results": 10
  }
  ```
- **Response**:
  ```json
  {
    "success": true,
    "results": [
      {
        "accession": "672",
        "title": "BRCA1...",
        "organism": "Homo sapiens",
        "length": "81189"
      }
    ],
    "total_found": 1
  }
  ```

### 4. `POST /download_sequence`
- **Purpose**: Download sequence from NCBI
- **Request Body**:
  ```json
  {
    "accession_id": "672",
    "database": "gene"
  }
  ```
- **Response**: FASTA file download

## Requirements

- **Python**: 3.7 or higher
- **Flask**: 3.0.0 (web framework)
- **Biopython**: 1.81 (bioinformatics library)
- **Internet Connection**: Required for NCBI database searches

## Troubleshooting

### Common Issues

1. **"Database search failed" Error**:
   - **Cause**: NCBI API rate limiting or invalid email
   - **Solution**: 
     - Ensure email is set correctly in `app.py`
     - Wait a few seconds between searches
     - Check internet connection

2. **No genes found**:
   - **Cause**: Sequence too short or no valid ORFs
   - **Solution**: 
     - Use longer sequences (minimum 60 nucleotides for ORF detection)
     - Ensure sequence contains valid start (ATG) and stop codons

3. **Import errors**:
   - **Cause**: Missing dependencies
   - **Solution**: 
     ```bash
     pip install -r requirements.txt
     ```

4. **Port already in use**:
   - **Cause**: Another application using port 5000
   - **Solution**: 
     - Change port in `app.py` (last line): `app.run(debug=True, host='0.0.0.0', port=5001)`
     - Or stop the other application

5. **Gene database search returns error**:
   - **Cause**: Different response structure from gene database
   - **Solution**: The code has been updated to handle both nucleotide and gene database structures. If issues persist, check the error message for details.

### Getting Help

- Check that all dependencies are installed: `pip list`
- Verify Python version: `python --version` (should be 3.7+)
- Check Flask is running: Look for "Running on http://..." message
- Review browser console for JavaScript errors (F12)

## Technical Details

### Gene Finding Algorithm

- **Minimum ORF Length**: 60 nucleotides (20 amino acids)
- **Start Codon**: ATG
- **Stop Codons**: TAA, TAG, TGA
- **Reading Frames**: 6 total (3 forward + 3 reverse complement)
- **Position Indexing**: 1-based (first nucleotide is position 1)

### Protein Translation

- Uses standard genetic code
- Stop codons translated as '*'
- Translation includes stop codon in sequence

### Gene Type Classification

- **Length-based**:
  - < 50 amino acids: Small Protein
  - 50-200: Medium Protein
  - 200-500: Large Protein
  - > 500: Very Large Protein
- **Composition-based**:
  - > 50% hydrophobic: Membrane Protein (predicted)
  - > 5% cysteine: Cysteine-rich Protein (predicted)

## License

This project is for educational purposes.

## Author

Created for Bioinformatics course project.

---

**Note**: This application is designed for educational and research purposes. For production use, consider adding error handling, input validation, and security measures.
