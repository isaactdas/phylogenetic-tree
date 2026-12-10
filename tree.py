
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator
from Bio.Phylo.TreeConstruction import DistanceTreeConstructor
import matplotlib.pyplot as plt

# Read the aligned DNA sequences
alignment = AlignIO.read("primates_fragment.fasta", "fasta")

# Calculate the distance matrix
calculator = DistanceCalculator("identity")
distance_matrix = calculator.get_distance(alignment)

# Generate the Neighbor Joining tree
constructor = DistanceTreeConstructor()
tree = constructor.nj(distance_matrix)

# Root the tree
tree.root_with_outgroup("Lemur_catta")

# Plot and save the tree
Phylo.draw(tree, do_show=False)
plt.title("Phylogenetic Tree of Primates")
plt.savefig("Primate_Tree.pdf", bbox_inches="tight")
