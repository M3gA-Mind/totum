"""Read a genome, as 23andMe gives it, and say what is known of five of its variants.

The file beside this program is made up: no person has it. To read your own, give the path of
the text file inside your download instead, and keep that file out of anything you share. Nothing
is sent anywhere, and no message shows a genotype.

For each variant on the list in `variants`, this says how many copies the file shows, and what
was measured about the molecule it changes, with where it was measured. It says nothing about
health, because that is not what was measured.
"""

# The list of variants, with what was measured about each, lives in the library
# program `variants`. The genome is read from the made-up file beside this one.
variants = use("variants")
genome = read_genotypes("genome_sample.txt")


# Prints:
#
#     Genotypes(23andMe, GRCh37, 6 rows from genome_sample.txt)
#     rs334 in HBB, p.Glu7Val: 0 of 2 copies.
#       Haemoglobin S. Purified and without oxygen, it stays dissolved only up to 17.3 +- 1
#       g/dl at 30 C, and above that it forms fibres.
#       Measured in haemoglobin purified from people with two copies.
#       Source: Noguchi, Torchia, and Schechter 1979, PNAS 76:4936.
#     rs671 in ALDH2, p.Glu504Lys: 0 of 2 copies.
#       Aldehyde dehydrogenase 2, which breaks down acetaldehyde. In livers with one copy it
#       worked at 17% of the rate in livers with none; with two, too little to measure.
#       Measured in 33 livers from surgery in Taiwan: 17 with no copy, 13 with one, 3 with
#       two.
#       Source: Lai and others 2014, Alcoholism: Clinical and Experimental Research 38:44.
#     rs1801133 in MTHFR, p.Ala222Val: 1 of 2 copies.
#       Methylenetetrahydrofolate reductase, an enzyme of folate. With one or two copies it
#       was less active, and lost more of its activity when heated.
#       Measured in extracts of white blood cells.
#       Source: Frosst and others 1995, Nature Genetics 10:111.
#     rs4680 in COMT, p.Val158Met: not read, because the file has no genotype for it.
#     rs4988235 in MCM6, NM_005915.6:c.1917+326C>T: 2 of 2 copies.
#       Not in a protein: a switch 14,000 bases before the gene for lactase. With A it turned
#       the gene on more: about 4 times more than with G in one study, and 2.8 against 2.2
#       times in another.
#       Measured in human gut cells grown in a dish (Caco-2).
#       Source: Troelsen and others 2003, Gastroenterology 125:1686; Olds and Sibley 2003,
#       Human Molecular Genetics 12:2333.
@main
def read_a_genome():
    """Print the file read, then a few lines for each listed variant."""
    print(genome)
    for line in variants.report(genome):
        print(line)
