"""Read a genome, as 23andMe gives it, and say what is known of five of its variants.

The file beside this program is made up: no person has it. To read your own, give the path of
the text file inside your download instead, and keep that file out of anything you share. Nothing
is sent anywhere, and no message shows a genotype.

For each variant on the list in `variants`, this says how many copies the file shows, and what
was measured about the molecule it changes, with where it was measured. It says nothing about
health, because that is not what was measured.
"""

from chemlean import *

variants = use("variants")
genome = read_genotypes("genome_sample.txt")

# Prints:
#
#     Genotypes(23andMe, GRCh37, 6 rows from genome_sample.txt)
#     rs334 in HBB, p.Glu7Val: 0 of 2 copies.
#       Measured: Haemoglobin S. Purified and without oxygen, it stays dissolved only up to 17.3 +- 1 g/dl at 30 C, and above that it forms fibres. (Noguchi, Torchia, and Schechter 1979, PNAS 76:4936; in haemoglobin purified from people with two copies.)
@main
def read_a_genome():
    print(genome)
    for line in variants.report(genome):
        print(line)
