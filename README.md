# PolyQ-Generator

Python-Skript, das eine polyQ-Kette (Glutamin, GLN) als α-Helix aufbaut
und als PDB-Datei speichert. Ich habe es für meine Bachelorarbeit (MD-Simulationen
mit GROMACS) als Startstruktur gebraucht.

## Wie es funktioniert

Die Atome werden einzeln platziert. Für jedes neue Atom werden Bindungslänge,
Bindungswinkel und Diederwinkel relativ zu den drei Atomen davor verwendet
(NeRF-Verfahren, mit NumPy). Das Rückgrat bekommt die Winkel einer α-Helix
(φ = −57°, ψ = −47°, ω = 180°), danach kommen Seitenkette und Wasserstoffe.

Jedes Residuum hat 17 Atome in der Reihenfolge:

"N, HN, CA, HA, CB, HB1, HB2, CG, HG1, HG2, CD, OE1, NE2, HE21, HE22, C, O"

## Benutzung

```
pip install numpy
python make_polyQ.py
```
Die Kettenlänge steht oben im Skript (`L = 20`) und kann beliebig variiert werden. Für die Bachelorarbeit mussten Ketten unterschiedlicher Länge erzeugt werden.
