from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QMainWindow, QApplication, QFileDialog
from PyQt5.uic import loadUi
import sys
import numpy as np
import re
from PyQt5.QtWidgets import QMessageBox
from typing import List, Tuple, Dict





   
class   MainUi(QMainWindow):
 
    """
    Hauptklasse für den Sequence Aligner - Tool zur Berechnung von Sequenzalignments
    
    Funktionen:
    - Globale Alignments (Needleman-Wunsch)
    - Lokale Alignments (Smith-Waterman) 
    - Progressives Multiple Alignment (Feng-Doolittle)
    - Unterstützung für Nukleotid- und Proteinsequenzen
    - GUI-basierte Eingabe und Ausgabe
    """
 
    GAP = "-"
    GAP_OPEN = -1
    GAP_EXT = -0.5


    def __init__(self):

        """
        startet die GUI und verbindet die Button-Funktionen
        """

        super(MainUi, self).__init__()

        loadUi("pyAligner.ui", self)
  
        self.searchSequenceButton.clicked.connect(self.load_file)
        self.alignButton.clicked.connect(self.run_alignment)
        self.resetButton.clicked.connect(self.reset_ui)
        self.saveButton.clicked.connect(self.save_alignment)
        self.loadButton.clicked.connect(self.load_alignment)



    
    def set_default_gap_costs(self):
        """
        Setzt die Standard-Gap-Kosten in der Benutzeroberfläche
        """
        self.gapOpening.setValue(self.GAP_OPEN)
        self.gapExtension.setValue(self.GAP_EXT)




    def load_file(self):
        """
        Lädt eine FASTA-Datei vom Dateisystem und zeigt den Inhalt im Eingabefeld an
        """
        filename, _ = QFileDialog.getOpenFileName(
        self, "Open FASTA File", "", "FASTA Files (*.fasta *.fa);;All Files (*)"
        )
        if filename:
         with open(filename, "r") as f:
            self.sequenceField.setPlainText(f.read())







    def save_alignment(self):
        """
        Lädt eine FASTA-Datei vom Dateisystem und zeigt den Inhalt im Eingabefeld an
        """
        filename, _ = QFileDialog.getSaveFileName(
        self, "Open FASTA File", "", "FASTA Files (*.fasta *.fa);;All Files (*)"
        )
        if filename:
            with open(filename, "w") as f:
                f.write(self.alignmentsOutput.toPlainText())





    def load_alignment(self):
        """
        Lädt ein gespeichertes Alignment aus einer Datei
        """
        filename, _ = QFileDialog.getOpenFileName(
        self, "Open FASTA File", "", "FASTA Files (*.fasta *.fa);;All Files (*)"
        )
        if filename:
             with open(filename, "r") as f:
                 self.sequenceField.setPlainText(f.read()) 





    def run_alignment(self):
        """
        Hauptfunktion zur Durchführung des Sequence-Alignments
        Verarbeitet Benutzereingaben, validiert Daten und startet den Alignment-Prozess
        """
        try:
            if not self.check_input():
                return
        
            seqs = self.sequenceField.toPlainText().strip()
            seq_type = self.sequenceList.currentText()
            algo = self.algorithmList.currentText()
            k = self.parameterK.value()
            gap_open = self.gapOpening.value()
            gap_extend = self.gapExtension.value()

            gap_open, gap_extend = self.validate_gap_costs(gap_open, gap_extend, seq_type)

            sequences = self.parse_fasta(seqs)
            

            if len(sequences) < 2:
                QMessageBox.warning(self, "Fehler", "Bitte mindestens 2 Sequenzen eingeben.")
                return

            alignment_results = []
            consensus = ""

            if len(sequences) > k:
                
                seq_list = [seq for _, seq in sequences]
                aligned_seqs = self.progressive_alignment(seq_list, gap_open, gap_extend, algo)
                
                alignment_text = ""
                for i, (header, original_seq) in enumerate(sequences):
                    alignment_text += f">{header}\n{aligned_seqs[i]}\n"
                
                alignment_results = aligned_seqs
                score = f"Progressive Alignment completed for {len(sequences)} sequences"
                
            else:
                seq1_header, seq1 = sequences[0]
                seq2_header, seq2 = sequences[1]
                
                if algo == "Needleman-Wunsch (Global)":
                    aligned_seq1, aligned_seq2, score_val = self.needleman_wunsch(seq1, seq2, gap_open, gap_extend)
                else: 
                    aligned_seq1, aligned_seq2, score_val = self.smith_waterman(seq1, seq2, gap_open, gap_extend)
                
                alignment_text = f">{seq1_header}\n{aligned_seq1}\n>{seq2_header}\n{aligned_seq2}"
                alignment_results = [aligned_seq1, aligned_seq2]
                score = f"Score: {score_val:.2f}"

            if alignment_results:
                consensus = self.build_consensus(alignment_results)
                self.alignmentsOutput.setPlainText(alignment_text)
                self.scoreOutput.setText(score)
                self.consensusOutput.setPlainText(consensus)

        except Exception as e:
            QMessageBox.critical(self, "Fehler", f"Unerwarteter Fehler: {str(e)}")
            import traceback
            print(f"Error: {traceback.format_exc()}")



    def scorer(self, a: str, b: str) -> int:
        """
        Einfache Scoring-Funktion: +1 für Match, -1 für Mismatch
        """
        return 1 if a == b else -1




    def needleman_wunsch(self, seq1: str, seq2: str, gap_open: float, gap_extend: float) -> Tuple[str, str, float]:
        """
        Implementierung des Needleman-Wunsch Algorithmus für globales Alignment
        
        Args:
            seq1: Erste Sequenz
            seq2: Zweite Sequenz
            gap_open: Kosten für Gap-Öffnung
            gap_extend: Kosten für Gap-Erweiterung
            
        Returns:
            Tuple: (alignierte_seq1, alignierte_seq2, alignment_score)
        """
        n, m = len(seq1), len(seq2)
        matrix = np.zeros((n+1, m+1), dtype=int)

        for i in range(1, n+1):
            matrix[i][0] = i * gap_open

        for j in range(1, m+1):
            matrix[0][j] = j * gap_open

        for i in range(1, n+1):
            for j in range(1, m+1):
                match = matrix[i-1][j-1] + self.scorer(seq1[i-1], seq2[j-1])
                delete = matrix[i-1][j] + gap_open
                insert = matrix[i][j-1] + gap_open
                matrix[i][j] = max(match, delete, insert)

        i, j = n, m
        s1_aln, s2_aln = [], []
        while i > 0 or j > 0:
            if i > 0 and j > 0 and matrix[i][j] == matrix[i-1][j-1] + self.scorer(seq1[i-1], seq2[j-1]):
                s1_aln.append(seq1[i-1])
                s2_aln.append(seq2[j-1])
                i -= 1
                j -= 1
            elif i > 0 and matrix[i][j] == matrix[i-1][j] + gap_open:
                s1_aln.append(seq1[i-1])
                s2_aln.append(self.GAP)
                i -= 1
            else:
                s1_aln.append(self.GAP)
                s2_aln.append(seq2[j-1])
                j -= 1

        return "".join(reversed(s1_aln)), "".join(reversed(s2_aln)), matrix[n][m]
    





    
    def smith_waterman(self, seq1: str, seq2: str, gap_open: float, gap_extend: float) -> Tuple[str, str, float]:
        """
        Implementierung des Smith-Waterman Algorithmus für lokales Alignment
        
        Args:
            seq1: Erste Sequenz
            seq2: Zweite Sequenz
            gap_open: Kosten für Gap-Öffnung
            gap_extend: Kosten für Gap-Erweiterung
            
        Returns:
            Tuple: (alignierte_seq1, alignierte_seq2, alignment_score)
        """
        n, m = len(seq1), len(seq2)
        matrix = np.zeros((n+1, m+1), dtype=int)
        traceback = np.zeros((n+1, m+1), dtype=int)

        STOP, LEFT, UP, DIAG = 0, 1, 2, 3

        max_score = 0
        max_pos = (0, 0)

        for i in range(1, n+1):
            for j in range(1, m+1):
                match = self.scorer(seq1[i-1], seq2[j-1])
                diag = matrix[i-1][j-1] + match
                delete = matrix[i-1][j] + gap_open
                insert = matrix[i][j-1] + gap_open

                best = max(0, diag, delete, insert)
                matrix[i][j] = best

                if best == 0:
                    traceback[i][j] = STOP
                elif best == diag:
                    traceback[i][j] = DIAG
                elif best == delete:
                    traceback[i][j] = UP
                elif best == insert:
                    traceback[i][j] = LEFT

                if best > max_score:
                    max_score = best
                    max_pos = (i, j)

        i, j = max_pos
        s1_aln, s2_aln = [], []

        while traceback[i][j] != STOP:
            if traceback[i][j] == DIAG:
                s1_aln.append(seq1[i-1])
                s2_aln.append(seq2[j-1])
                i -= 1
                j -= 1
            elif traceback[i][j] == UP:
                s1_aln.append(seq1[i-1])
                s2_aln.append(self.GAP)
                i -= 1
            elif traceback[i][j] == LEFT:
                s1_aln.append(self.GAP)
                s2_aln.append(seq2[j-1])
                j -= 1

        return "".join(reversed(s1_aln)), "".join(reversed(s2_aln)), max_score





    def validate_gap_costs(self, gap_open: float, gap_extend: float, seq_type: str) -> Tuple[float, float]:
        """
        Validiert die Gap-Kosten und setzt Standardwerte falls notwendig
        
        Args:
            gap_open: Eingegebene Gap-Öffnungskosten
            gap_extend: Eingegebene Gap-Erweiterungskosten
            seq_type: Sequenztyp (nucleotide/protein)
            
        Returns:
            Tuple: (validierte_gap_open, validierte_gap_extend)
        """
        if gap_open == 0 and gap_extend == 0:
            return self.GAP_OPEN, self.GAP_EXT
        
        if gap_open == 0 and gap_extend != 0:
            return self.GAP_OPEN, gap_extend
        
        if gap_extend == 0 and gap_open != 0:
            return gap_open, self.GAP_EXT
        
        return gap_open, gap_extend







    def progressive_alignment(self, sequences: List[str], gap_open: float, gap_extend: float, algorithm: str) -> List[str]:
        """
        Vereinfachtes progressives Alignment nach Feng-Doolittle Prinzip
        für multiple Sequenzalignments
        
        Args:
            sequences: Liste der zu alignierenden Sequenzen
            gap_open: Gap-Öffnungskosten
            gap_extend: Gap-Erweiterungskosten
            algorithm: Verwendeter Algorithmus (Needleman-Wunsch/Smith-Waterman)
            
        Returns:
            Liste der alignierten Sequenzen
        """
        if len(sequences) < 2:
            return sequences

        
        if algorithm == "Needleman-Wunsch (Global)":
            aln1, aln2, _ = self.needleman_wunsch(sequences[0], sequences[1], gap_open, gap_extend)
        else:
            aln1, aln2, _ = self.smith_waterman(sequences[0], sequences[1], gap_open, gap_extend)
        
        current_alignment = [aln1, aln2]

        for i in range(2, len(sequences)):
            next_seq = sequences[i]
            
            consensus = self.build_consensus(current_alignment)
            
            if algorithm == "Needleman-Wunsch (Global)":
                aln_cons, aln_seq, _ = self.needleman_wunsch(consensus, next_seq, gap_open, gap_extend)
            else:
                aln_cons, aln_seq, _ = self.smith_waterman(consensus, next_seq, gap_open, gap_extend)
  
            
            expanded_alignment = self.expand_alignment(current_alignment, aln_cons, aln_seq)
            current_alignment = expanded_alignment

        return current_alignment
    






    def expand_alignment(self, current_alignment: List[str], aligned_consensus: str, new_aligned_seq: str) -> List[str]:
        """
        Erweitert das aktuelle Alignment basierend auf Gaps im alignierten Konsensus
        
        Args:
            current_alignment: Aktuelles Alignment
            aligned_consensus: Alignierter Konsensus
            new_aligned_seq: Neue alignierte Sequenz
            
        Returns:
            Erweitertes Alignment
        """
        expanded = []
        
        for seq in current_alignment:
            new_seq = ""
            seq_pos = 0
            
            for cons_char in aligned_consensus:
                if cons_char == self.GAP:
                    new_seq += self.GAP
                else:
                    if seq_pos < len(seq):
                        new_seq += seq[seq_pos]
                        seq_pos += 1
                    else:
                        new_seq += self.GAP
            
            expanded.append(new_seq)
        
        expanded.append(new_aligned_seq)
        return expanded





    def build_consensus(self, alignment: List[str]) -> str:
        """
        Berechnet die Konsensussequenz durch Mehrheitsentscheid pro Spalte
        
        Args:
            alignment: Liste der alignierten Sequenzen
            
        Returns:
            Konsensussequenz
        """
        consensus = []
        for col in zip(*alignment):
            counts = {}
            for base in col:
                if base != self.GAP:
                    counts[base] = counts.get(base, 0) + 1
            consensus.append(max(counts, key=counts.get) if counts else self.GAP)
        return "".join(consensus)







    def is_fasta(self, text: str) -> bool:
        """
        Validiert das FASTA-Format der Eingabe
        
        Args:
            text: Eingegebener Text
            
        Returns:
            True wenn gültiges FASTA-Format
        """        lines = [l.strip() for l in text.splitlines() if l.strip()]
        
        if not lines:
            QMessageBox.warning(self, "Invalid Input", "The input is empty.")
            return False
            
        if not lines[0].startswith(">"):
            QMessageBox.warning(self, "Invalid FASTA Format", "FASTA format must start with a '>' header line.")
            return False

        # Prüfe ob mindestens eine Sequenzzeile existiert
        sequence_lines = [line for line in lines[1:] if line and not line.startswith(">")]
        if not sequence_lines:
            QMessageBox.warning(self, "Invalid FASTA Format", "No sequence data found after header.")
            return False

        return True




    def check_input(self):
        """"
        Hauptvalidierungsfunktion für Benutzereingaben
        
        Returns:
            True wenn alle Eingaben gültig sind
        """
        raw_text = self.sequenceField.toPlainText().strip()
        selected_type = self.sequenceList.currentText()

        if not self.is_fasta(raw_text):
            return False

        if not self.validate_sequence(raw_text, selected_type):
            return False

        return True






    def validate_sequence(self, text: str, seq_type: str) -> bool:
        """
        Validiert die Sequenzzeichen basierend auf dem ausgewählten Sequenztyp
        
        Args:
            text: Sequenztext
            seq_type: Sequenztyp (nucleotide/protein)
            
        Returns:
            True wenn alle Zeichen gültig sind
        """
        lines = [l.strip() for l in text.splitlines() if l.strip()]
        seq_lines = [line for line in lines if not line.startswith(">")]
        seq = "".join(seq_lines).upper()  
        
        if not seq:  
            QMessageBox.warning(self, "Invalid Input", "The sequence is empty.")
            return False
        
        if seq_type.lower() == "nucleotide":
            allowed_chars = set("ACGTUN*-")
            invalid_chars = set(seq) - allowed_chars
            if invalid_chars:
                QMessageBox.warning(
                    self, 
                    "Invalid Nucleotide Sequence", 
                    f"Invalid characters for nucleotide sequence: {', '.join(invalid_chars)}\n"
                    f"Allowed characters: A, C, G, T, U, N, *, -"
                )
                return False
                
        elif seq_type.lower() == "protein":
            allowed_chars = set("ACDEFGHIKLMNPQRSTVWY*-") 
            invalid_chars = set(seq) - allowed_chars
            if invalid_chars:
                QMessageBox.warning(
                    self, 
                    "Invalid Protein Sequence", 
                    f"Invalid characters for protein sequence: {', '.join(invalid_chars)}\n"
                    f"Allowed characters: A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y, *, -"
                )
                return False
        else:
            QMessageBox.warning(self, "Error", "Invalid sequence type selected.")
            return False
        
        return True








    def parse_fasta(self, text: str):
        """
        Parst Multi-FASTA Eingabe in eine Liste von Sequenzen
        
        Args:
            text: FASTA-formatierter Text
            
        Returns:
            Liste von Tupeln: (Header, Sequenz)
        """
        sequences = []
        header = None
        seq_lines = []

        for line in text.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):  
                if header and seq_lines:
                    sequences.append((header, "".join(seq_lines)))
                    seq_lines = []
                header = line[1:].strip()
            else:
                seq_lines.append(line)

        if header and seq_lines:
            sequences.append((header, "".join(seq_lines)))

        return sequences
    








    def reset_ui(self):
        """
        Setzt die Benutzeroberfläche auf Standardwerte zurück
        """
        self.sequenceField.clear()
        self.alignmentsOutput.clear()
        self.scoreOutput.setText("")
        self.consensusOutput.clear()
        self.set_default_gap_costs()     







if __name__ == "__main__":
    """
    Hauptprogramm: Startet die GUI-Anwendung
    """
    app = QApplication(sys.argv)
    ui = MainUi()
    ui.show()
    app.exec_()
    