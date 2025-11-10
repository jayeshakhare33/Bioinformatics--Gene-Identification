from flask import Flask, render_template, request, jsonify, send_file
from Bio import SeqIO
from Bio.Seq import Seq
from Bio import Entrez
import io
import re
from typing import List, Dict, Tuple

app = Flask(__name__)

# NCBI requires email for API access
Entrez.email = "jayeshakhare33@gmail.com"  # Change this to your email


class GeneFinder:
    """Class to identify genes in DNA sequences"""
    
    # Start codon (ATG)
    START_CODON = "ATG"
    
    # Stop codons
    STOP_CODONS = ["TAA", "TAG", "TGA"]
    
    def __init__(self, sequence: str):
        self.sequence = sequence.upper().replace(" ", "").replace("\n", "")
        self.genes = []
    
    def find_genes(self) -> List[Dict]:
        """Find all potential genes (ORFs) in the sequence"""
        genes = []
        
        # Check all three reading frames in forward direction
        for frame in range(3):
            genes.extend(self._find_genes_in_frame(self.sequence[frame:], frame, "forward"))
        
        # Check reverse complement in all three reading frames
        reverse_seq = str(Seq(self.sequence).reverse_complement())
        for frame in range(3):
            genes.extend(self._find_genes_in_frame(reverse_seq[frame:], frame, "reverse"))
        
        # Sort by start position
        genes.sort(key=lambda x: x['start_position'])
        
        self.genes = genes
        return genes
    
    def _find_genes_in_frame(self, seq: str, frame_offset: int, direction: str) -> List[Dict]:
        """Find genes in a specific reading frame"""
        genes = []
        i = 0
        
        while i < len(seq) - 2:
            # Look for start codon
            if seq[i:i+3] == self.START_CODON:
                start_pos = i + frame_offset
                
                # Look for stop codon
                j = i + 3
                while j < len(seq) - 2:
                    codon = seq[j:j+3]
                    if codon in self.STOP_CODONS:
                        stop_pos = j + 2 + frame_offset  # +2 to include the last nucleotide of stop codon
                        
                        gene_seq = seq[i:j+3]
                        gene_length = len(gene_seq)
                        
                        # Only include genes with minimum length (at least 60 nucleotides = 20 amino acids)
                        if gene_length >= 60:
                            # Translate DNA to protein
                            dna_seq_obj = Seq(gene_seq)
                            protein_seq = str(dna_seq_obj.translate(to_stop=False))
                            
                            genes.append({
                                'start_position': start_pos + 1,  # 1-indexed for display
                                'stop_position': stop_pos + 1,    # 1-indexed for display
                                'length': gene_length,
                                'sequence': gene_seq,
                                'protein_sequence': protein_seq,
                                'protein_length': len(protein_seq),
                                'frame': frame_offset + 1,
                                'direction': direction,
                                'nucleotide_positions': list(range(start_pos + 1, stop_pos + 2)),
                                'gene_type': 'Unknown'  # Will be identified later
                            })
                        
                        i = j + 3
                        break
                    j += 3
                else:
                    # No stop codon found, move to next position
                    i += 1
            else:
                i += 1
        
        return genes
    
    def get_nucleotide_positions(self) -> Dict[int, str]:
        """Get all nucleotide positions in the sequence"""
        positions = {}
        for i, nucleotide in enumerate(self.sequence, start=1):
            positions[i] = nucleotide
        return positions
    
    def identify_gene_types(self) -> List[Dict]:
        """Identify gene types using BLAST search"""
        updated_genes = []
        for gene in self.genes:
            try:
                # Use BLAST to identify gene type
                protein_seq = gene['protein_sequence']
                
                # Perform BLAST search (this can take time)
                # For now, we'll do a quick identification based on sequence characteristics
                gene_type = self._identify_gene_type(protein_seq)
                gene['gene_type'] = gene_type
                
                updated_genes.append(gene)
            except Exception as e:
                gene['gene_type'] = f'Unknown (Error: {str(e)})'
                updated_genes.append(gene)
        
        return updated_genes
    
    def _identify_gene_type(self, protein_seq: str) -> str:
        """Identify gene type based on protein sequence characteristics"""
        # Remove stop codon (*) for analysis
        seq = protein_seq.replace('*', '')
        
        if len(seq) < 10:
            return 'Short ORF'
        
        # Check for common protein motifs/patterns
        # This is a simplified identification - in practice, BLAST would be used
        
        # Check for common start patterns
        if seq.startswith('M'):
            # Check length categories
            if len(seq) < 50:
                return 'Small Protein'
            elif len(seq) < 200:
                return 'Medium Protein'
            elif len(seq) < 500:
                return 'Large Protein'
            else:
                return 'Very Large Protein'
        
        # Check for specific amino acid composition
        hydrophobic = sum(1 for aa in seq if aa in 'AILMFWV')
        hydrophilic = sum(1 for aa in seq if aa in 'RKDENQSTY')
        
        if hydrophobic / len(seq) > 0.5:
            return 'Membrane Protein (predicted)'
        elif 'C' in seq and seq.count('C') >= len(seq) * 0.05:
            return 'Cysteine-rich Protein (predicted)'
        else:
            return 'Protein ORF'


@app.route('/')
def index():
    """Main page"""
    return render_template('index.html')


@app.route('/analyze', methods=['POST'])
def analyze():
    """Analyze DNA sequence and identify genes"""
    try:
        data = request.get_json()
        dna_sequence = data.get('sequence', '').strip()
        
        if not dna_sequence:
            return jsonify({'error': 'No DNA sequence provided'}), 400
        
        # Validate DNA sequence (only A, T, G, C)
        if not re.match(r'^[ATGCatgc\s\n]+$', dna_sequence):
            return jsonify({'error': 'Invalid DNA sequence. Only A, T, G, C are allowed.'}), 400
        
        # Find genes
        finder = GeneFinder(dna_sequence)
        genes = finder.find_genes()
        
        # Identify gene types and add protein sequences
        genes = finder.identify_gene_types()
        
        nucleotide_positions = finder.get_nucleotide_positions()
        
        return jsonify({
            'success': True,
            'sequence_length': len(finder.sequence),
            'nucleotide_positions': nucleotide_positions,
            'genes': genes,
            'total_genes': len(genes)
        })
    
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/download_sequence', methods=['POST'])
def download_sequence():
    """Download sequence from NCBI database"""
    try:
        data = request.get_json()
        accession_id = data.get('accession_id', '').strip()
        database = data.get('database', 'nucleotide').strip()
        
        if not accession_id:
            return jsonify({'error': 'No accession ID provided'}), 400
        
        # Fetch sequence from NCBI
        handle = Entrez.efetch(db=database, id=accession_id, rettype="fasta", retmode="text")
        sequence_data = handle.read()
        handle.close()
        
        # Create a file-like object
        output = io.BytesIO()
        output.write(sequence_data.encode('utf-8'))
        output.seek(0)
        
        filename = f"{accession_id}.fasta"
        
        return send_file(
            output,
            mimetype='text/plain',
            as_attachment=True,
            download_name=filename
        )
    
    except Exception as e:
        return jsonify({'error': f'Failed to download sequence: {str(e)}'}), 500


@app.route('/search_database', methods=['POST'])
def search_database():
    """Search NCBI database for sequences"""
    try:
        data = request.get_json()
        search_term = data.get('search_term', '').strip()
        database = data.get('database', 'nucleotide').strip()
        max_results = int(data.get('max_results', 10))
        
        if not search_term:
            return jsonify({'error': 'No search term provided'}), 400
        
        # Search NCBI
        handle = Entrez.esearch(db=database, term=search_term, retmax=max_results)
        record = Entrez.read(handle)
        handle.close()
        
        if not record['IdList']:
            return jsonify({'error': 'No results found'}), 404
        
        # Get summary for each ID
        ids = ','.join(record['IdList'])
        handle = Entrez.esummary(db=database, id=ids)
        summaries = Entrez.read(handle)
        handle.close()
        
        results = []
        
        # Handle different response structures for different databases
        # Gene database returns a dict with 'DocumentSummarySet' -> 'DocumentSummary' -> list
        # Nucleotide database returns a dict with ID keys -> dict values
        if isinstance(summaries, dict):
            # Check for DocumentSummarySet structure (gene database)
            if 'DocumentSummarySet' in summaries:
                doc_summary_set = summaries['DocumentSummarySet']
                if isinstance(doc_summary_set, dict) and 'DocumentSummary' in doc_summary_set:
                    summaries = doc_summary_set['DocumentSummary']
                elif isinstance(doc_summary_set, list):
                    summaries = doc_summary_set
            # Check if keys are numeric IDs (nucleotide database)
            elif all(isinstance(k, str) and (k.isdigit() or k.replace('.', '').isdigit()) for k in summaries.keys() if k):
                summaries = list(summaries.values())
            # If it's a dict but we're not sure, try to extract values
            elif len(summaries) > 0:
                # Try to get the first value to see if it's a list
                first_key = list(summaries.keys())[0]
                if isinstance(summaries[first_key], list):
                    summaries = summaries[first_key]
                else:
                    summaries = list(summaries.values())
        
        # Ensure summaries is a list
        if not isinstance(summaries, list):
            summaries = [summaries] if summaries else []
        
        for summary in summaries:
            # Handle both dict and string responses
            if isinstance(summary, str):
                # If summary is a string, create a basic entry
                results.append({
                    'accession': summary,
                    'title': 'N/A',
                    'organism': 'N/A',
                    'length': 'N/A'
                })
            elif isinstance(summary, dict):
                # Handle different field names for different databases
                accession = summary.get('AccessionVersion') or summary.get('Id') or summary.get('uid', 'N/A')
                title = summary.get('Title') or summary.get('Name') or summary.get('Description', 'N/A')
                organism = summary.get('Organism') or summary.get('ScientificName', 'N/A')
                length = summary.get('Length') or summary.get('ChrLength', 'N/A')
                
                results.append({
                    'accession': str(accession),
                    'title': str(title),
                    'organism': str(organism),
                    'length': str(length)
                })
            else:
                # Fallback for unexpected types
                results.append({
                    'accession': str(summary) if summary else 'N/A',
                    'title': 'N/A',
                    'organism': 'N/A',
                    'length': 'N/A'
                })
        
        return jsonify({
            'success': True,
            'results': results,
            'total_found': int(record['Count'])
        })
    
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        return jsonify({
            'error': f'Database search failed: {str(e)}',
            'details': error_details if app.debug else None
        }), 500


if __name__ == '__main__':
    app.run(debug=True, host='0.0.0.0', port=5000)

