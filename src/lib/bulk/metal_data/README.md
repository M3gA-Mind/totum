# Waterloo metal tests

- [SAE 1015 normalized steel](https://fde.uwaterloo.ca/Fde/Materials/Steel/Lowcarbon/sae1015KeshavanTens.html).
  The archive digitized Keshavan's tensile-test graph. The CSV contains all nine
  post-yield hardening rows through maximum load from its MPa table. The first
  five choose the curve. The last four check it. The stress bounds allow 1.02 MPa, one full unit of the published precision. The
  strain bounds cover the printed
  digits. The error of digitizing the graph is unpublished.
- [SAE 1045 normalized steel](https://fde.uwaterloo.ca/Fde/Materials/Steel/Sae1045/sae1045_187BHN.html).
  The CSV contains all 20 original test rows, with total strain amplitude,
  reversals to failure, and stress amplitude in ksi. The four shortest lives
  precede the 4000-reversal Basquin window. Of the remaining 16, the eight
  shortest lives choose the curve and the eight longest check it.

The SAE 1045 data are copyright © 1999 Fatigue Design and Evaluation
Committee of the SAE and Rexnord Corp. The source distributes the data under
the GNU General Public License, version 2 or any later version, without warranty.
