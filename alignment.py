from Bio import Entrez
from Bio import SeqIO
from Bio import Align 
Entrez.email = "A.N.Other@example.com"
list_species = ["Danio rerio", "Mus musculus", "Pan troglodytes", "Homo sapiens"]
Sequences = {}
aligner = Align.PairwiseAligner(match_score=2, mismatch_score=-1, open_gap_score=-3, extend_gap_score=-1)
for species in list_species:
    stream = Entrez.esearch(db = "nucleotide", term = f"{species}[Orgn] AND TP53[Gene]")
    record = Entrez.read(stream)
    record["IdList"]
    best_sequence = None
    for id in record["IdList"]:
      stream = Entrez.efetch(db = "nucleotide", id = id, rettype="gb", retmode="text")
      record_seq = SeqIO.read(stream, "gb")
      len(record_seq.seq)

      if len(record_seq.seq) < 5000 and (best_sequence is None or len(record_seq.seq) > len(best_sequence.seq)):
        best_sequence = record_seq
        
     
    Sequences[species] = best_sequence
    print(len(best_sequence.seq))



for i in range(len(list_species)):
   for j in range(i + 1, len(list_species)):
      aligner.mode = "local"
      score = aligner.score(str(Sequences[list_species[i]].seq), str(Sequences[list_species[j]].seq))
      alignments = aligner.align(str(Sequences[list_species[i]].seq), str(Sequences[list_species[j]].seq))
      alignments = alignments[0]
      aligned_length = alignments.length
      Percentage_finalscore = score / min(len(str(Sequences[list_species[i]].seq)), len(str(Sequences[list_species[j]].seq))*2) * 100
      Percentage_finalscore = min(Percentage_finalscore, 100)
      print(f"Similarity between {list_species[i]} and {list_species[j]}: {Percentage_finalscore:.2f}%")