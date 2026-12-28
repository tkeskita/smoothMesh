"""
Calculates and prints maximum difference in point locations
between two argument ASCII OpenFOAM polyMesh point files
"""

import sys
import re
import io
from math import sqrt

pointsFile1 = str(sys.argv[1])
pointsFile2 = str(sys.argv[2])

# Regex pattern for coordinate rows in the file
pattern = re.compile(r"^\(([\d\.\-e]+)\ ([\d\.\-e]+)\ ([\d\.\-e]+)\)$")

data1 = ''
with open(pointsFile1, 'r') as file:
    data1 = file.read()

data2 = ''
with open(pointsFile2, 'r') as file:
    data2 = file.read()

maxSqrDistance = 0.0
maxX1 = 0.0
maxY1 = 0.0
maxZ1 = 0.0

for row1, row2 in zip(data1.split("\n"), data2.split("\n")):
    match1 = re.match(pattern, row1)
    match2 = re.match(pattern, row2)

    if (match1 and match2):
        x1 = float(match1.group(1))
        y1 = float(match1.group(2))
        z1 = float(match1.group(3))
        x2 = float(match2.group(1))
        y2 = float(match2.group(2))
        z2 = float(match2.group(3))

        sqrDistance = (x2-x1)**2 + (y2-y1)**2 + (z2-z1)**2
        if (sqrDistance > maxSqrDistance):
            maxSqrDistance = sqrDistance
            maxX1 = x1
            maxY1 = y1
            maxZ1 = z1

if (maxSqrDistance > 1e-4):
    print("ERROR: Maximum difference in mesh points is " + str(sqrt(maxSqrDistance)) + " located at (" + str(maxX1) + " " + str(maxY1) + " " + str(maxZ1) + ")")
    sys.exit(1)

print("PASS: Maximum difference in mesh points is " + str(sqrt(maxSqrDistance)) + " located at (" + str(maxX1) + " " + str(maxY1) + " " + str(maxZ1) + ")")
sys.exit(0)
