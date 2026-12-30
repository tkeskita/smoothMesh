/*---------------------------------------------------------------------------*\
Application
    smoothMesh

Description
    Smooth internal mesh points to improve mesh quality
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "polyMesh.H"
#include "Time.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"
#include "ReadFields.H"
#include "syncTools.H"
#include "meshTools.H"
#include <bits/stdc++.h> // For std::stack
#include "vectorList.H"
#include "stringListOps.H"  // For stringListOps::findMatching()
#include "ListOps.H"
#include "wordReList.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"
#include "edgeMesh.H"
#include <fstream> // for fileExists
#include "PackedBoolList.H"

#include "smoothMeshCommon.H"
#include "orthogonalBoundaryBlending.C"
#include "boundaryPointSmoothing.C"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Help function to find internal points of the argument mesh.
// Updates argument boolList accordingly: true for internal points
// (including processor points) and false for boundary points.

int findInternalMeshPoints
(
    const fvMesh& mesh,
    boolList& isInternalPoint
)
{
    // Work list for boundary points
    boolList isBoundaryPoint(mesh.nPoints(), false);

    // Add points on boundary patches, except not
    // processor patches nor empty patches
    const faceList& faces = mesh.faces();
    forAll(getPolyBoundaryMesh(mesh), patchI)
    {
        const polyPatch& pp = getPolyBoundaryMesh(mesh)[patchI];

        // Skip processor and empty patches
        if (isA<processorPolyPatch>(pp))
            continue;

        // No smoothing for non-3D meshes
        if (isA<emptyPolyPatch>(pp))
        {
            FatalError
                << "Smoothing of non-3D meshes (meshes with type empty patches) is not supported"
                << endl << abort(FatalError);
        }

        const label startI = mesh.boundary()[patchI].start();
        const label endI = startI + mesh.boundary()[patchI].Cf().size();

        for (label faceI = startI; faceI < endI; faceI++)
        {
            const face& f = mesh.faces()[faceI];
            forAll (f, pointI)
            {
                const label i = faces[faceI][pointI];
                isBoundaryPoint[i] = true;
            }
        }
    }

    // Synchronize boundary points, because convex mesh corner points
    // may participate in a decomposition where the point is wrongly
    // classified as internal on one processor and correctly as
    // boundary point on other processors due to no boundary faces on
    // the internal processor
    syncPL(isBoundaryPoint, orEqOp<bool>(), false);

    const PackedBoolList isMasterPoint(syncTools::getMasterPoints(mesh));
    label nPoints = 0;

    forAll(mesh.points(), pointI)
    {
        // Point is internal if it's not a boundary point
        isInternalPoint[pointI] = (! isBoundaryPoint[pointI]);

        if ((isInternalPoint[pointI]) and (isMasterPoint[pointI]))
            ++nPoints;
    }

    const label sumNPoints = returnReduce(nPoints, sumOp<label>());
    return sumNPoints;
}


// Function for centroidal smoothing of internal mesh points.

Foam::tmp<Foam::pointField> centroidalSmoothing
(
    const fvMesh& mesh,
    const boolList isInternalPoint,
    const bool doBoundarySmoothing
)
{
    // Centroidal smoothing algorithm

    // Calculate number and sum of surrounding cell center
    // coordinates

    vectorField cellPoints(mesh.nPoints(), Zero);

    labelList nPoints(mesh.nPoints(), Zero);

    forAll(mesh.points(), pointI)
    {
        // Carry out centroidal smoothing only for internal points
        // if boundary point smoothing is disabled
        if ((! doBoundarySmoothing) and (! isInternalPoint[pointI]))
        {
            continue;
        }

        const labelList& pCells = mesh.pointCells(pointI);

        // Number of points
        nPoints[pointI] = pCells.size();

        // Sum of cell center coordinates
        for (const label celli : pCells)
        {
            cellPoints[pointI] += mesh.cellCentres()[celli];
        }
    }

    // Synchronize among processors
    syncPL(cellPoints, plusEqOp<vector>(), UNDEF_VECTOR);
    syncPL(nPoints, plusEqOp<label>(), label(0));

    // Calculate new point locations
    // - init with fallback value (the current mesh points)
    tmp<pointField> tnewPoints(new pointField(mesh.points()));
    auto& newPoints = tnewPoints.ref();

    forAll(newPoints, pointI)
    {
        // centroidal point
        if (nPoints[pointI])
        {
            newPoints[pointI] =
                cellPoints[pointI] / nPoints[pointI];
        }
    }

    return tnewPoints;
}


// Help function to return distance to current mesh point with index
// pointI from argument coords.

double getPointDistance
(
    const vector coords1,
    const vector coords2
)
{
    const vector v = coords2 - coords1;
    return mag(v);
}


/////////////////////////////////////////////
// Help functions for aspectRatioSmoothing //
/////////////////////////////////////////////

// Generate a lists of neighbour points from pointPoints where the
// point pair share a cell. This classifies e.g. opposite corner
// points of a hex (two edges apart) as neighbors. Used in
// aspectRatioSmoothing.

int generatePointCellPoints
(
    const fvMesh& mesh,
    labelListList& pointCellPoints
)
{
    forAll (mesh.points(), pointI)
    {
        forAll (mesh.pointCells(pointI), pointCellI)
        {
            const label cellI = mesh.pointCells(pointI)[pointCellI];
            forAll (mesh.cellPoints(cellI), pointCPI)
            {
                const label pointPointI = mesh.cellPoints(cellI)[pointCPI];
                if (pointI == pointPointI)
                    continue;

                // Add if not already added
                if (findIndex(pointCellPoints[pointI], pointPointI) == -1)
                {
                    pointCellPoints[pointI].append(pointPointI);
                }
            }
        }
    }

    return 0;
}


// Help function for aspectRatioSmoothing to find out Nth closest
// point index position. Search is done either among only boundary
// points if pointI is a boundary point, or otherwise all points.

label findAppropriateClosestPointLabel
(
    const labelList& pointPoints,
    const labelList& sLabels,
    const label pointI,
    const boolList& isInternalPoint,
    const label position
)
{
    label counter = 0;

    forAll(sLabels, i)
    {
        const label labelI = sLabels[i];
        const label neighPointI = pointPoints[labelI];

        // For boundary points, consider only other boundary points
        if ((! isInternalPoint[pointI]) and (isInternalPoint[neighPointI]))
        {
            continue;
        }

        if (counter == position)
        {
            return labelI;
        }

        ++counter;
    }

    return UNDEF_LABEL;
}


// Help function to check whether two closest points for each point
// share a cell. Check is made for all mesh points. Used in
// aspectRatioSmoothing.

int areClosestTwoPointsOnSameCell
(
    const fvMesh& mesh,
    const List<vectorList>& closestPoints,
    const List<vectorList>& localClosestPoints,
    const labelListList& localClosestPointIs,
    const labelListList& pointCellPoints,
    const double distanceTolerance,
    boolList& hasCommonCell
)
{
    forAll (mesh.points(), pointI)
    {
        // Default is no shared cell
        hasCommonCell[pointI] = false;

        if (((localClosestPoints[pointI][0] == closestPoints[pointI][0]) and
            (localClosestPoints[pointI][1] == closestPoints[pointI][1])) or
            ((localClosestPoints[pointI][0] == closestPoints[pointI][1]) and
            (localClosestPoints[pointI][1] == closestPoints[pointI][0])))
        {
            // Local closest point indices
            const label pointI1 = localClosestPointIs[pointI][0];
            const label pointI2 = localClosestPointIs[pointI][1];

            // Test for closest two points sharing a cell
            hasCommonCell[pointI] = (findIndex(pointCellPoints[pointI1], pointI2) >= 0);
        }
    }

    return 0;
}


// Help function for aspectRatioSmoothing to find out closest
// three points (connected by edges) to each point

int findClosestPoints
(
    const fvMesh& mesh,
    const boolList& isInternalPoint,
    List<vectorList>& closestPoints,
    boolList& hasCommonCell,
    const labelListList& pointCellPoints,
    const double distanceTolerance
)
{
    // Storage for local closest points
    List<vectorList> localClosestPoints(mesh.nPoints());
    labelListList localClosestPointIs(mesh.nPoints());

    // Initialize local closest points
    forAll (mesh.points(), pointI)
    {
        const vector cCoords = mesh.points()[pointI];
        const labelList& pointPoints = mesh.pointPoints()[pointI];
        const label nPoints = pointPoints.size();
        List<scalar> edgeLengths(nPoints, 0.0);

        // Calculate edge lengths and put into list
        forAll(pointPoints, pointPointI)
        {
            const label neighPointI = pointPoints[pointPointI];
            const double edgeLength = getPointDistance(mesh.points()[neighPointI], cCoords);
            edgeLengths[pointPointI] = edgeLength;
        }

        // Get order of sorted edgeLength
        // openfoam.com :
        // const labelList sLabels(Foam::sortedOrder(edgeLengths));
        //
        // openfoam.com and openfoam.org :
        labelList sLabels;
        Foam::sortedOrder(edgeLengths, sLabels);

        // Find correct closest point indices depending on whether
        // this is a boundary point or an internal point
        const label cLabel1 = findAppropriateClosestPointLabel(pointPoints, sLabels, pointI, isInternalPoint, 0);
        const label cLabel2 = findAppropriateClosestPointLabel(pointPoints, sLabels, pointI, isInternalPoint, 1);
        const label cLabel3 = findAppropriateClosestPointLabel(pointPoints, sLabels, pointI, isInternalPoint, 2);

        // Point locations of closest neighbor points
        if (cLabel1 != UNDEF_LABEL)
        {
            const vector vec = mesh.points()[pointPoints[cLabel1]] - mesh.points()[pointI];
            localClosestPointIs[pointI].append(pointPoints[cLabel1]);
            localClosestPoints[pointI].append(vec);
        }

        if (cLabel2 != UNDEF_LABEL)
        {
            const vector vec = mesh.points()[pointPoints[cLabel2]] - mesh.points()[pointI];
            localClosestPointIs[pointI].append(pointPoints[cLabel2]);
            localClosestPoints[pointI].append(vec);
        }

        if (cLabel3 != UNDEF_LABEL)
        {
            const vector vec = mesh.points()[pointPoints[cLabel3]] - mesh.points()[pointI];
            localClosestPoints[pointI].append(vec);
            // Note: No need to store pointPoints[cLabel3], since we
            // care only about two closest points sharing a cell
        }

        // Pad to three elements
        localClosestPoints[pointI].setSize(3, UNDEF_VECTOR);
    }

    // Find three closest points among all processors
    syncVecList(mesh, localClosestPoints, closestPoints, 3);

    // Find cases where the first two closest points share a cell
    areClosestTwoPointsOnSameCell(mesh, closestPoints, localClosestPoints, localClosestPointIs, pointCellPoints, distanceTolerance, hasCommonCell);
    syncPL(hasCommonCell, orEqOp<bool>(), false);

    return 0;
}

// Help function for aspectRatioSmoothing to identify point locations
// of two short edge points which don't share cells.  Calculates also
// a blending fraction used for weighting the coordinates with
// centroidal smoothing coordinates. Blending fraction is set to zero
// if points share a cell, to prevent smoothing in that case.

double calcARSmoothingRatio
(
    const vectorList& closestPoint,
    const bool hasCommonCell,
    const bool isInternalPoint
)
{
    // Do nothing if the points are part of a common cell
    if (hasCommonCell)
    {
        return 0.0;
    }

    if ((closestPoint[0] == ZERO_VECTOR) or (closestPoint[1] == ZERO_VECTOR))
    {
        FatalError << "Closest points are zeros" << endl << abort(FatalError);
    }

    const double lengthRatio1 = mag(closestPoint[1]) / mag(closestPoint[0]);
    const double lengthRatio2 = mag(closestPoint[2]) / mag(closestPoint[1]);

    // Aspect ratio treatment for internal points
    if (isInternalPoint)
    {
        // Minimum and maximum edge length ratios for detecting and
        // blending high aspect ratio.
        const double minRatio = 1.5;
        const double maxRatio = 3.0;

        // Blending fraction is applied if two closest points have similar
        // length, and if the third closest point is clearly farther away.
        if ((lengthRatio1 < minRatio) and (lengthRatio2 > minRatio))
        {
            const double frac = (lengthRatio2 - minRatio) / (maxRatio - minRatio);
            const double blendFrac = min(1.0, max(0.0, frac));
            return blendFrac;
        }
    }

    // Aspect ratio treatment for boundary points, to help
    // with edge folding when mesh is contracting against feature
    // edges
    else
    {
        const double minRatio = 1.0;
        const double maxRatio = 2.0;
        const double frac = (lengthRatio1 - minRatio) / (maxRatio - minRatio);
        const double blendFrac = min(1.0, max(0.0, frac));
        return blendFrac;
    }

    return 0.0;
}

// Special smoothing algorithm for high aspect ratio cells. Blends
// resulting coordinates with centroidal point coordinates.

Foam::tmp<Foam::pointField> aspectRatioSmoothing
(
    const fvMesh& mesh,
    const boolList& isInternalPoint,
    const pointField& centroidalPoints,
    const labelListList& pointCellPoints,
    const double distanceTolerance
)
{
    // Storage for surrounding point locations (relative to current
    // point) of closest edge points
    const label nPoints = mesh.nPoints();
    List<vectorList> closestPoints(mesh.nPoints());

    // Boolean to mark that the two shortest local edge points share a cell
    List<bool> hasCommonCell(nPoints, false);

    // New point locations storage
    tmp<pointField> tNewPoints(new pointField(nPoints, Zero));
    auto& newPoints = tNewPoints.ref();

    // Initialize with centroidal coordinates
    forAll(centroidalPoints, pointI)
    {
        newPoints[pointI] = centroidalPoints[pointI];
    }

    // Find closest points among processors
    findClosestPoints(mesh, isInternalPoint, closestPoints, hasCommonCell, pointCellPoints, distanceTolerance);

    // Calculate closest middle point coordinates and blend with centroidal coordinates
    forAll(mesh.points(), pointI)
    {
        const double blendFrac = calcARSmoothingRatio(closestPoints[pointI], hasCommonCell[pointI], isInternalPoint[pointI]);

        if (blendFrac > 0.0)
        {
            const vector aCoords = mesh.points()[pointI] + (closestPoints[pointI][0] + closestPoints[pointI][1]) / 2.0;
            const vector newCoords = (1.0 - blendFrac) * centroidalPoints[pointI] + blendFrac * aCoords;
            newPoints[pointI] = newCoords;
        }
    }

    return tNewPoints;
}


// Quality control function which prohibits the decrease of edge
// length by freezing points to current locations, if edge length is
// below minEdgeLength and length is decreasing. This feature is used
// to limit the squishing or compression of cells near concave
// features.

int restrictEdgeShortening
(
    const fvMesh& mesh,
    pointField& origPoints,
    const double minEdgeLength,
    const bool totalMinFreeze,
    boolList& isFrozenPoint,
    boolList& isTooShortEdgePoint
)
{
    forAll(origPoints, pointI)
    {
        if (isFrozenPoint[pointI])
            continue;

        const vector cCoords = mesh.points()[pointI];
        const vector nCoords = origPoints[pointI];

        // Calculate shortest edge length from current mesh point and
        // new mesh point
        double shortestCurrentEdgeLength = GREAT;
        double shortestNewEdgeLength = GREAT;
        forAll(mesh.pointPoints(pointI), pointPpI)
        {
            const label neighI = mesh.pointPoints(pointI)[pointPpI];
            const double testCurrentLength = getPointDistance(mesh.points()[neighI], cCoords);
            if (testCurrentLength < shortestCurrentEdgeLength)
                shortestCurrentEdgeLength = testCurrentLength;
            const double testNewLength = getPointDistance(mesh.points()[neighI], nCoords);
            if (testNewLength < shortestNewEdgeLength)
                shortestNewEdgeLength = testNewLength;
        }

        // Unconditional freeze below minEdgeLength (totalMinFreeze option)
        const double shortestLength = min(shortestNewEdgeLength, shortestCurrentEdgeLength);
        if (totalMinFreeze and (shortestLength < minEdgeLength))
        {
            isFrozenPoint[pointI] = true;
            isTooShortEdgePoint[pointI] = true;
        }

        // Otherwise freeze only if edge length decreases and length
        // is below threshold value
        else if ((shortestNewEdgeLength < minEdgeLength) and
                 (shortestNewEdgeLength < shortestCurrentEdgeLength))
        {
            isFrozenPoint[pointI] = true;
            isTooShortEdgePoint[pointI] = true;
        }
    }

    return 0;
}


// Quality control function to constrain the length of a step jump to
// new coordinates by an absolute length value. This increases the
// stability of the smoothing process, in case target coordinates are
// far off.

int constrainMaxStepLength
(
    const fvMesh& mesh,
    pointField& origPoints,
    const double maxStepLength,
    const double relStepFrac,
    const scalarList& minEdgeLengths
)
{
    // Copy original point locations for work area
    vectorList newPoints(mesh.nPoints(), UNDEF_VECTOR);

    forAll(newPoints, pointI)
        newPoints[pointI] = origPoints[pointI];

    forAll(origPoints, pointI)
    {
        const vector cCoords = mesh.points()[pointI];
        const vector stepDir = origPoints[pointI] - cCoords;
        const double stepLen = mag(stepDir);
        const double maxStepLen = relStepFrac * min(maxStepLength, minEdgeLengths[pointI]);

        if (stepLen > maxStepLen)
        {
            const vector normStep = stepDir / stepLen;
            newPoints[pointI] = cCoords + maxStepLen * normStep;
        }
    }

    // Save new point coordinates to original point field
    forAll(origPoints, pointI)
    {
        origPoints[pointI] = newPoints[pointI];
    }

    return 0;
}


///////////////////////////////////////////////////////
// Help functions for restrictEdgeAngleDeterioration //
///////////////////////////////////////////////////////

// Calculate sum of angles (in radians) between two unit vectors p0
// and p1. The angle is calculated as a sum of two angles: First
// between p0 and a center unit vector cC, then cC and p1. This allows
// >180 degree angles e.g. for face edge-edge angle. Note: Assumes
// unit length for all vectors.

double calcEdgeCenterEdgeAngle
(
    const vector p0,
    const vector cC,
    const vector p1
)
{
    const double cosA0 = p0 & cC;
    const double cosA1 = cC & p1;

    // Ensure cos angle is in sane range before calling arc cos
    static const double MAX = 0.99999;
    const double cosAlpha0 = std::max(-MAX, std::min(MAX, cosA0));
    const double angle0 = std::acos(cosAlpha0);
    const double cosAlpha1 = std::max(-MAX, std::min(MAX, cosA1));
    const double angle1 = std::acos(cosAlpha1);

    return angle0 + angle1;
}

// Find the neighbour mesh point indices neighPI1 and neighPI2 for the
// point with index pointI, where all points are part of face index
// faceI.

int getNeighbourPoints
(
    const fvMesh& mesh,
    const label centerPointI,
    const label faceI,
    label *neighPI1,
    label *neighPI2
)
{
    int i = 0;
    const face facePoints = mesh.faces()[faceI];
    const label nPoints = facePoints.size();

    forAll(facePoints, pointI)
    {
        if (facePoints[pointI] == centerPointI)
        {
            // Handle index wrapping at beginning and at end
            label prevI = pointI - 1;
            if (pointI == 0)
                prevI = nPoints - 1;

            label nextI = pointI + 1;
            if (pointI == nPoints - 1)
                nextI = 0;

            *neighPI1 = facePoints[prevI];
            *neighPI2 = facePoints[nextI];
            return 0;
        }
        i++;
    }

    FatalError << "Sanity broken, didn't find neighbour points for center point "
               << centerPointI << " and face " << faceI << endl
               << abort(FatalError);

    return 0;
}


// Restrict decrease of smallest edge-edge angles and increase of
// largest edge-edge angles for edges from given point to neighbor
// points

int restrictEdgeAngle
(
    const fvMesh& mesh,
    const pointField& newPoints,
    boolList& isFrozenPoint,
    boolList& isTooSmallEdgeAnglePoint,
    boolList& isTooLargeEdgeAnglePoint,
    const point faceCenter,
    const label pointI,
    const label neighPI1,
    const label neighPI2,
    const double minEdgeAngleInDegrees,
    const double maxEdgeAngleInDegrees
)
{
    const point p0 = newPoints[pointI];
    const vector v1t = newPoints[neighPI1] - p0;
    const vector v1 = v1t / mag(v1t);
    const vector v2t = newPoints[neighPI2] - p0;
    const vector v2 = v2t / mag(v2t);
    const vector vCt = faceCenter - p0;
    const vector vC = vCt / mag(vCt);

    const double angleRad = calcEdgeCenterEdgeAngle(v1, vC, v2);
    const double angleDeg = 180.0 * angleRad / M_PI;

    // Freeze points if angle is not between allowed range
    if (angleDeg < minEdgeAngleInDegrees)
    {
        isFrozenPoint[pointI] = true;
        isFrozenPoint[neighPI1] = true;
        isFrozenPoint[neighPI2] = true;
        isTooSmallEdgeAnglePoint[pointI] = true;
        isTooSmallEdgeAnglePoint[neighPI1] = true;
        isTooSmallEdgeAnglePoint[neighPI2] = true;
    }

    if (angleDeg > maxEdgeAngleInDegrees)
    {
        isFrozenPoint[pointI] = true;
        isFrozenPoint[neighPI1] = true;
        isFrozenPoint[neighPI2] = true;
        isTooLargeEdgeAnglePoint[pointI] = true;
        isTooLargeEdgeAnglePoint[neighPI1] = true;
        isTooLargeEdgeAnglePoint[neighPI2] = true;
    }

    return 0;
}


// Restrict decrease of smallest edge-edge angles and increase of
// largest edge-edge angles when angle is below minAngle (in
// degrees). This is meant to avoid creation of self-intersections and
// concave faces.

int restrictEdgeAngleDeterioration
(
    const fvMesh& mesh,
    pointField& newPoints,
    const double minEdgeAngleInDegrees,
    const double maxEdgeAngleInDegrees,
    const boolList& isInternalPoint,
    boolList& isFrozenPoint,
    boolList& isTooSmallEdgeAnglePoint,
    boolList& isTooLargeEdgeAnglePoint
)
{
    // New frozen point storage
    boolList newFrozenPoint = boolList(isFrozenPoint.size(), false);

    forAll(mesh.points(), pointI)
    {
        // Loop through all faces at this point
        forAll(mesh.pointFaces()[pointI], pointFI)
        {
            // For both face edges connected at this point, find the
            // other end point indices
            label neighPI1 = UNDEF_LABEL;
            label neighPI2 = UNDEF_LABEL;
            const label faceI = mesh.pointFaces()[pointI][pointFI];
            getNeighbourPoints(mesh, pointI, faceI, &neighPI1, &neighPI2);

            // Use current mesh face center. Note: Would be more
            // accurate to calculate new face center from newPoints,
            // but that would require extra computations. Let's see if
            // this is accurate enough.
            const point faceCenter = mesh.Cf()[faceI];

            // Calculate angles and freeze points if needed
            restrictEdgeAngle(mesh, newPoints, newFrozenPoint, isTooSmallEdgeAnglePoint, isTooLargeEdgeAnglePoint, faceCenter, pointI, neighPI1, neighPI2, minEdgeAngleInDegrees, maxEdgeAngleInDegrees);
        }
    }

    // Add new frozen points
    forAll(isFrozenPoint, pointI)
    {
        if (newFrozenPoint[pointI])
        {
            isFrozenPoint[pointI] = true;
        }
    }

    return 0;
}

///////////////////////////////////////////////////////
// Help functions for restrictFaceAngleDeterioration //
///////////////////////////////////////////////////////

// Map face angle information from edges to points

int mapCurrentMinMaxFaceAnglesToPoints
(
    const fvMesh& mesh,
    const List<double>& minFaceAnglesForEdges,
    const List<double>& maxFaceAnglesForEdges,
    List<double>& minFaceAnglesForPoints,
    List<double>& maxFaceAnglesForPoints
)
{
    forAll(mesh.points(), pointI)
    {
        minFaceAnglesForPoints[pointI] = 2.0 * M_PI;
        maxFaceAnglesForPoints[pointI] = 0.0;
    }

    forAll(mesh.edges(), edgeI)
    {
        const edge e = mesh.edges()[edgeI];

        {
            const label pointI = e.start();
            if (minFaceAnglesForPoints[pointI] > minFaceAnglesForEdges[edgeI])
                minFaceAnglesForPoints[pointI] = minFaceAnglesForEdges[edgeI];
            if (maxFaceAnglesForPoints[pointI] < maxFaceAnglesForEdges[edgeI])
                maxFaceAnglesForPoints[pointI] = maxFaceAnglesForEdges[edgeI];
        }

        {
            const label pointI = e.end();
            if (minFaceAnglesForPoints[pointI] > minFaceAnglesForEdges[edgeI])
                minFaceAnglesForPoints[pointI] = minFaceAnglesForEdges[edgeI];
            if (maxFaceAnglesForPoints[pointI] < maxFaceAnglesForEdges[edgeI])
                maxFaceAnglesForPoints[pointI] = maxFaceAnglesForEdges[edgeI];
        }
    }

    return 0;
}

// Calculate minimum and maximum face angles from the collection of
// precalculated point data projected on the edge normal plane

int calcMinMaxFinalProjectedAngle
(
    const label nCells,
    const vectorList& pVecs,
    const vectorList& cVecs,
    const labelList& faceIs,
    const labelList& f0Is,
    const labelList& f1Is,
    double& minFaceAngle,
    double& maxFaceAngle
)
{
    double minAngle = 2.0 * M_PI;
    double maxAngle = 0.0;

    for (label i = 0; i < nCells; ++i)
    {
        const label f0I = f0Is[i];
        const label f1I = f1Is[i];
        const vector p0 = pVecs[f0I];
        const vector p1 = pVecs[f1I];
        const vector cC = cVecs[i];
        const double angle = calcEdgeCenterEdgeAngle(p0, cC, p1);

        if (angle < minAngle)
            minAngle = angle;
        if (angle > maxAngle)
            maxAngle = angle;
    }

    minFaceAngle = minAngle;
    maxFaceAngle = maxAngle;

    return 0;
}

// Find the pair of faces in face index list faceIs which are part of
// the cell cellI, and store the face label pair.

int findCellFacePair
(
    const fvMesh& mesh,
    const label cellI,
    const labelList& faceIs,
    const labelListList& cellFaces,
    label& f0I,
    label& f1I
)
{
    label face0I = UNDEF_LABEL;
    label face1I = UNDEF_LABEL;
    static const int nInternalFaces = mesh.owner().size();

    forAll (cellFaces[cellI], cellFaceI)
    {
        const label faceI = cellFaces[cellI][cellFaceI];
        const label faceIsI = findIndex(faceIs, faceI);

        if (faceIsI >= 0)
        {
            if (face0I == UNDEF_LABEL)
            {
                face0I = faceIsI;
            }
            else if (face1I == UNDEF_LABEL)
            {
                face1I = faceIsI;
            }
            else
            {
                FatalError << "Sanity broken, more than two edge faces belong to same cell" << endl << abort(FatalError);
            }
        }
    }

    // Sanity check
    if ((face0I == UNDEF_LABEL) or (face1I == UNDEF_LABEL) or (face0I == face1I) or (cellI == UNDEF_LABEL))
    {
        Info << "faceIs";
        for (int i = 0; i < faceIs.size(); ++i)
            Info << " " << faceIs[i];
        Info << " nInternalFaces " << nInternalFaces;
        Info << " cellI " << cellI << endl;
        Info << " cellFaces[cellI] " << cellFaces[cellI] << endl;
        FatalError << "Sanity broken, didn't find face pairs for cell "
                   << cellI << ". Face indices: " << face0I << " " << face1I << endl
                   << abort(FatalError);
    }

    // Save the face pair
    f0I = face0I;
    f1I = face1I;

    return 0;
}

// Calculate face center for face faceI as a weighted average of point coordinates.
// If point label pointI1 > -1, then that point is assumed to be at coords1.
// If point label pointI2 > -1, then that point is assumed to be at coords2.

vector calcFaceCenter
(
    const fvMesh& mesh,
    const label faceI,
    const label pointI1,
    const vector coords1,
    const label pointI2,
    const vector coords2
)
{
    vector center = vector(0, 0, 0);

    forAll(mesh.faces()[faceI], facePointI)
    {
        const label pointI = mesh.faces()[faceI][facePointI];

        if ((pointI1 >= 0) and (pointI == pointI1))
            center += coords1;
        else if ((pointI2 >= 0) and (pointI == pointI2))
            center += coords2;
        else
            center += mesh.points()[pointI];
    }

    center /= double(mesh.faces()[faceI].size());

    return center;
}

// Calculate minimum and maximum face angles for a single edge, with
// optional move of pointI1 to coords1 and pointI2 to coords2.

int calcMinMaxFaceAngleForEdge
(
    const fvMesh& mesh,
    const labelListList& cellFaces,
    const label edgeI,
    double& minFaceAngle,
    double& maxFaceAngle,
    const int pointI1,
    const vector coords1,
    const int pointI2,
    const vector coords2
)
{
    // Find all faces of this edge
    const labelList edgeFaces = mesh.edgeFaces(edgeI);
    const label nFaces = edgeFaces.size();

    const edge e = mesh.edges()[edgeI];

    // Edge start point coordinates
    const label e0I = e.start();
    vector e0 = mesh.points()[e0I];
    if ((pointI1 >= 0) and (e0I == pointI1))
        e0 = coords1;
    else if ((pointI2 >= 0) and (e0I == pointI2))
        e0 = coords2;

    // Edge end point coordinates
    const label e1I = e.end();
    vector e1 = mesh.points()[e1I];
    if ((pointI1 >= 0) and (e1I == pointI1))
        e1 = coords1;
    else if ((pointI2 >= 0) and (e1I == pointI2))
        e1 = coords2;

    // Edge center coordinates
    const vector cCoords = 0.5 * (e0 + e1);

    // Edge normal vector
    const vector eVec = (e1 - e0) / mag(e1 - e0);

    // Note: Edge center and edge normal vector defines the plane
    // where points are projected to, prior to angle calculation.

    // Calculate the projected face center vectors
    vectorList pVecs(nFaces, UNDEF_VECTOR);  // projected coordinates
    labelList faceIs(nFaces, UNDEF_LABEL);  // face indices of edge faces

    forAll(edgeFaces, edgeFaceI)
    {
        // Get face center coordinates
        const label faceI = edgeFaces[edgeFaceI];
        const vector fCoords = calcFaceCenter(mesh, faceI, pointI1, coords1, pointI2, coords2);

        // Project face center to the plane
        const vector cf = cCoords - fCoords;
        const double dotProd = cf & eVec;
        const vector pCoords = fCoords + dotProd * eVec;

        // Save projected face center coordinate vector
        const vector cp = (pCoords - cCoords) / mag(pCoords - cCoords);
        pVecs[edgeFaceI] = cp;

        // Save face index for pairing below
        faceIs[edgeFaceI] = faceI;
    }

    // Face-face angles are to be calculated for face pairs
    // belonging to all cells of the edge. There are always
    // exactly two faces for each cell, connected at the
    // edge. Search face indices for the face pairs.

    const labelList edgeCells = mesh.edgeCells(edgeI);
    const int nCells = edgeCells.size();
    labelList f0Is(nCells, UNDEF_LABEL);  // index of first face of the cell
    labelList f1Is(nCells, UNDEF_LABEL);  // index of second face of the cell
    vectorList cVecs(nCells, UNDEF_VECTOR);  // projected cell center coordinates

    // Calculate, project and save projected cell center coordinates
    forAll(edgeCells, i)
    {
        findCellFacePair(mesh, edgeCells[i], faceIs, cellFaces, f0Is[i], f1Is[i]);
        const label cellI = edgeCells[i];
        const vector cellCenter = mesh.C()[cellI];
        const vector cf = cCoords - cellCenter;
        const double dotProd = cf & eVec;
        const vector pCoords = cellCenter + dotProd * eVec;
        const vector cp = (pCoords - cCoords) / mag(pCoords - cCoords);
        cVecs[i] = cp;
    }

    // Finally calculate the minimum and maximum angles using the
    // projected point data and save to storage
    calcMinMaxFinalProjectedAngle(nCells, pVecs, cVecs, faceIs, f0Is, f1Is, minFaceAngle, maxFaceAngle);

    return 0;
}

// Wrapper for calcMinMaxEdgeAngle for current mesh points

int calcMinMaxFaceAngleForCurrentMeshEdge
(
    const fvMesh& mesh,
    const labelListList& cellFaces,
    const label edgeI,
    double& minFaceAngle,
    double& maxFaceAngle
)
{
    static const vector dummy = vector(0, 0, 0);
    calcMinMaxFaceAngleForEdge(mesh, cellFaces, edgeI, minFaceAngle, maxFaceAngle, -1, dummy, -1, dummy);
    return 0;
}

// Calculate and store the minimum face angles for all mesh
// edges

int calcCurrentMinMaxFaceAnglesForEdges
(
    const fvMesh& mesh,
    const labelListList& cellFaces,
    List<double>& minFaceAnglesForEdges,
    List<double>& maxFaceAnglesForEdges
)
{
    forAll(mesh.edges(), edgeI)
    {
        double minAngle;
        double maxAngle;
        calcMinMaxFaceAngleForCurrentMeshEdge(mesh, cellFaces, edgeI, minAngle, maxAngle);
        minFaceAnglesForEdges[edgeI] = minAngle;
        maxFaceAnglesForEdges[edgeI] = maxAngle;
    }

    return 0;
}

// Calculate and store minimum and maximum face angle for argument
// first point pointI1, with optional movement of pointI2 to given
// coordinates.

int calcMinMaxFaceAngleForPoint
(
    const fvMesh& mesh,
    const labelListList& cellFaces,
    const int pointI1,
    const vector coords1,
    const int pointI2,
    const vector coords2,
    double& minFaceAngle,
    double& maxFaceAngle
)
{
    // Initialize
    minFaceAngle = 2.0 * M_PI;
    maxFaceAngle = 0.0;

    // Loop over all point edges to find min and max angle

    forAll(mesh.pointEdges()[pointI1], pointEdgeI)
    {
        double minAngle;
        double maxAngle;
        const label edgeI = mesh.pointEdges()[pointI1][pointEdgeI];
        calcMinMaxFaceAngleForEdge(mesh, cellFaces, edgeI, minAngle, maxAngle, pointI1, coords1, pointI2, coords2);

        if (minFaceAngle > minAngle)
            minFaceAngle = minAngle;
        if (maxFaceAngle < maxAngle)
            maxFaceAngle = maxAngle;
    }

    return 0;
}


// Quality control function to restrict the decrease of smallest
// face-face angles when angle is below minAngle (in degrees). This is
// meant to avoid creation of self-intersections. The face-face angle
// can be thought of a measure which quantifies squishing or folding
// of cell faces. In addition to prohibiting the deterioration of
// face-face angles of each point, it is also necessary to freeze
// movement of neighbouring points if their movement would deteriorate
// the angles at the current point.

int restrictFaceAngleDeterioration
(
    const fvMesh& mesh,
    const labelListList& cellFaces,
    pointField& origPoints,
    const double minFaceAngleInDegrees,
    const double maxFaceAngleInDegrees,
    boolList& isFrozenPoint,
    boolList& isTooSmallFaceAnglePoint,
    boolList& isTooLargeFaceAnglePoint
)
{
    // Calculate minimum and maximum face angles for all edges from
    // current mesh
    static const size_t nEdges = size_t(mesh.nEdges());
    List<double> currentMinAnglesForEdges(nEdges, GREAT);
    List<double> currentMaxAnglesForEdges(nEdges, GREAT);
    calcCurrentMinMaxFaceAnglesForEdges(mesh, cellFaces, currentMinAnglesForEdges, currentMaxAnglesForEdges);

    // Map face angle information from edges to points
    static const size_t nPoints = size_t(mesh.nPoints());
    List<double> currentMinAnglesForPoints(nPoints, GREAT);
    List<double> currentMaxAnglesForPoints(nPoints, GREAT);
    mapCurrentMinMaxFaceAnglesToPoints(mesh, currentMinAnglesForEdges, currentMaxAnglesForEdges, currentMinAnglesForPoints, currentMaxAnglesForPoints);

    // Use a stack to walk through all points. If a point is frozen by
    // it's neighbour then the point must be processed again to allow
    // recursive neighbour freezing. Use of stack is needed, since
    // list of items to be processed is modified on the run.
    std::stack<label> pointStack;

    // Initialize stack with all points. Angle calculation must be
    // made for all points, also boundary points, in order to be able
    // to stop angle deterioration at boundary by neighbour point
    // movement
    forAll(origPoints, pointI)
        pointStack.push(pointI);

    while (! pointStack.empty())
    {
        // Get and remove a point label from stack.
        const label pointI = pointStack.top();
        pointStack.pop();

        // 1. Check nothing for points whose face angles are in good range

        const double smallAngle = M_PI * minFaceAngleInDegrees / 180.0;
        const double largeAngle = M_PI * maxFaceAngleInDegrees / 180.0;

        if ((currentMinAnglesForPoints[pointI] > smallAngle) and
            (currentMaxAnglesForPoints[pointI] < largeAngle))
            continue;

        const vector cCoords = mesh.points()[pointI];
        vector nCoords = origPoints[pointI];

        // If this point is already frozen, set coordinates to current
        // mesh coordinates
        if (isFrozenPoint[pointI])
            nCoords = cCoords;

        // 2. Calculate new face angles for this point, if it's not
        // frozen. This point is hypothetically moved to new
        // coordinates, while surrounding points are kept at current
        // locations. Freeze this point if angle change with the move
        // of this point deteriorates the angles.

        if (nCoords != cCoords)
        {
            double newMinFaceAngle;
            double newMaxFaceAngle;
            calcMinMaxFaceAngleForPoint(mesh, cellFaces, pointI, nCoords, -1, nCoords, newMinFaceAngle, newMaxFaceAngle);

            if ((newMinFaceAngle < smallAngle) and
                (newMinFaceAngle < currentMinAnglesForPoints[pointI]))
            {
                // Freeze this point (self freeze)
                nCoords = cCoords;
                isFrozenPoint[pointI] = true;
                isTooSmallFaceAnglePoint[pointI] = true;
            }

            if ((newMaxFaceAngle > largeAngle) and
                (newMaxFaceAngle > currentMaxAnglesForPoints[pointI]))
            {
                // Freeze this point (self freeze)
                nCoords = cCoords;
                isFrozenPoint[pointI] = true;
                isTooLargeFaceAnglePoint[pointI] = true;
            }
        }

        // 3. Calculate the effect from all neighbouring point movements
        // to face angles at this point. Freeze the neighbour point if
        // angle becomes worse than it currently is.

        forAll(mesh.pointPoints()[pointI], pointNI)
        {
            const label neighPointI = mesh.pointPoints()[pointI][pointNI];
            const vector neighCoords = origPoints[neighPointI];

            // Skip this neighbour point if it's not moving
            if (isFrozenPoint[neighPointI])
                continue;
            if (neighCoords == mesh.points()[neighPointI])
                continue;

            double newMinFaceAngle;
            double newMaxFaceAngle;
            calcMinMaxFaceAngleForPoint(mesh, cellFaces, pointI, nCoords, neighPointI, neighCoords, newMinFaceAngle, newMaxFaceAngle);

            if ((newMinFaceAngle < smallAngle) and
                (newMinFaceAngle < currentMinAnglesForPoints[pointI]))
            {
                // Freeze the neighbour point (neighbour freeze)
                isFrozenPoint[neighPointI] = true;
                isTooSmallFaceAnglePoint[neighPointI] = true;

                // Add neighbour point index to stack list, as it
                // needs to be (re)checked after neighbour freezing
                pointStack.push(neighPointI);
            }

            if ((newMaxFaceAngle > largeAngle) and
                (newMaxFaceAngle > currentMaxAnglesForPoints[pointI]))
            {
                // Freeze the neighbour point (neighbour freeze)
                isFrozenPoint[neighPointI] = true;
                isTooLargeFaceAnglePoint[neighPointI] = true;

                // Add neighbour point index to stack list, as it
                // needs to be (re)checked after neighbour freezing
                pointStack.push(neighPointI);
            }
        }
    }

    return 0;
}


// Quality control function to restrict the twisting of faces more
// than given maximum face twist angle deviation from the normal plane
// (in degrees). This is meant to avoid creation of low quality or
// negative volume decomposition tets reported by checkMesh.

int restrictFaceTwistDeterioration
(
    const fvMesh& mesh,
    const pointField& newPoints,
    const double maxFaceTwistAngleInDegrees,
    boolList& isFrozenPoint,
    boolList& isTooTwistedFacePoint,
    const double distanceTolerance
)
{
    forAll(mesh.faces(), faceI)
    {
        const vector nf = getNf(mesh, faceI);
        const vector Cf = getCf(mesh, faceI);

        const labelList& facePointIs = mesh.faces()[faceI];
        for (const label facePointI : facePointIs)
        {
            const point p = mesh.points()[facePointI];
            const point projP = projectPointToPlane(p, Cf, nf, distanceTolerance);
            const point cP = (p + projP)/2.0;
            const vector p0 = p - Cf;
            const vector p0Norm = p0/mag(p0);
            const vector pMid = cP - Cf;
            const vector pMidNorm = pMid/mag(pMid);
            const vector p1 = projP - Cf;
            const vector p1Norm = p1/mag(p1);
            const double angleDeg = 180.0 * calcEdgeCenterEdgeAngle(p0Norm, pMidNorm, p1Norm) / M_PI;

            // Freeze all face points if angle is too large
            if (angleDeg > maxFaceTwistAngleInDegrees)
            {
                for (const label pointI: facePointIs)
                {
                    isFrozenPoint[pointI] = true;
                    isTooTwistedFacePoint[pointI] = true;
                }
            }
        }
    }

    syncPL(isTooTwistedFacePoint, orEqOp<bool>(), false);

    return 0;
}


// Help function to get patch numbers from a given command line option

labelList getPatchIdsForOption
(
    const fvMesh& mesh,
    const Foam::argList& args,
    const word optionName
)
{
    labelList patchIds;

    const polyBoundaryMesh& patches = getPolyBoundaryMesh(mesh);
    labelHashSet patchesHashSet(patches.size());

    if (args.optionFound(optionName))
    {
        patchesHashSet = patches.patchSet
        (
            wordReList(args.optionLookup(optionName)())
        );

        forAllConstIter(labelHashSet, patchesHashSet, iter)
        {
            const label id = iter.key();
            if (findIndex(patchIds, id) == -1)
            {
                patchIds.append(id);
            }
        }
    }
    return patchIds;
}


// Calculate and return mesh statistics: the minimum and maximum edge
// length of the current mesh, and the total perimeter of the mesh,
// calculated as a sum of bounding box side lengths

int getMeshStats
(
    const fvMesh& mesh,
    scalarList& minEdgeLengths,
    double& minEdgeLength,
    double& maxEdgeLength,
    double& meshPerimeter
)
{
    double minLength = VGREAT;
    double maxLength = 0.0;
    double bbMinX = VGREAT;
    double bbMaxX = -VGREAT;
    double bbMinY = VGREAT;
    double bbMaxY = -VGREAT;
    double bbMinZ = VGREAT;
    double bbMaxZ = -VGREAT;

    forAll(minEdgeLengths, pointI)
    {
        minEdgeLengths[pointI] = VGREAT;
    }

    forAll(mesh.edges(), edgeI)
    {
        const edge e = mesh.edges()[edgeI];

        const label startI = e.start();
        const vector startCoords = mesh.points()[startI];
        const label endI = e.end();
        const vector endCoords = mesh.points()[endI];

        const double length = mag(vector(endCoords - startCoords));

        if (length < minEdgeLengths[startI])
            minEdgeLengths[startI] = length;
        if (length < minEdgeLengths[endI])
            minEdgeLengths[endI] = length;

        if (length < minLength)
            minLength = length;
        if (length > maxLength)
            maxLength = length;

        // Bounding box update
        if (startCoords[0] < bbMinX) { bbMinX = startCoords[0]; }
        if (startCoords[1] < bbMinY) { bbMinY = startCoords[1]; }
        if (startCoords[2] < bbMinZ) { bbMinZ = startCoords[2]; }
        if (startCoords[0] > bbMaxX) { bbMaxX = startCoords[0]; }
        if (startCoords[1] > bbMaxY) { bbMaxY = startCoords[1]; }
        if (startCoords[2] > bbMaxZ) { bbMaxZ = startCoords[2]; }

        if (endCoords[0] < bbMinX) { bbMinX = endCoords[0]; }
        if (endCoords[1] < bbMinY) { bbMinY = endCoords[1]; }
        if (endCoords[2] < bbMinZ) { bbMinZ = endCoords[2]; }
        if (endCoords[0] > bbMaxX) { bbMaxX = endCoords[0]; }
        if (endCoords[1] > bbMaxY) { bbMaxY = endCoords[1]; }
        if (endCoords[2] > bbMaxZ) { bbMaxZ = endCoords[2]; }
    }

    // Synchronize and combine the list of frozen points
    syncPL(minEdgeLengths, minEqOp<scalar>(), VGREAT);

    const double meshMinLength = returnReduce(minLength, minOp<double>());
    const double meshMaxLength = returnReduce(maxLength, maxOp<double>());
    const double meshBbMinX = returnReduce(bbMinX, minOp<double>());
    const double meshBbMaxX = returnReduce(bbMaxX, maxOp<double>());
    const double meshBbMinY = returnReduce(bbMinY, minOp<double>());
    const double meshBbMaxY = returnReduce(bbMaxY, maxOp<double>());
    const double meshBbMinZ = returnReduce(bbMinZ, minOp<double>());
    const double meshBbMaxZ = returnReduce(bbMaxZ, maxOp<double>());

    minEdgeLength = meshMinLength;
    maxEdgeLength = meshMaxLength;
    meshPerimeter = meshBbMaxX - meshBbMinX + meshBbMaxY - meshBbMinY + meshBbMaxZ + meshBbMinZ;

    return 0;
}

// Calculate the maximum relative change in the point positions, to be
// used as a measure of residual of smoothing

double calculateResidual
(
    const fvMesh& mesh,
    const pointField& newPoints,
    const boolList& isInternalPoint,
    const double maxStepLength,
    const double relStepFrac,
    const scalarList& minEdgeLengths
)
{
    scalar maxStep = ZERO;

    forAll(isInternalPoint, pointI)
    {
        const double maxStepLen = relStepFrac * min(maxStepLength, minEdgeLengths[pointI]);
        const scalar distance =
            mag(newPoints[pointI] - mesh.points()[pointI]) / maxStepLen;

        if (distance > maxStep)
        {
            maxStep = distance;
        }
    }

    const scalar maxMaxStep = returnReduce(maxStep, maxOp<scalar>());

    return maxMaxStep;
}


// Help function to generate lists of cell faces for all cells

int generateCellFaces
(
    const fvMesh& mesh,
    labelListList& cellFaces
)
{
    // Traverse internal faces
    forAll (mesh.owner(), faceI)
    {
        const label cellI = mesh.owner()[faceI];
        cellFaces[cellI].append(faceI);
    }

    forAll (mesh.neighbour(), faceI)
    {
        const label cellI = mesh.neighbour()[faceI];
        cellFaces[cellI].append(faceI);

        // Sanity check, can be removed after confirming this never triggers
        if (cellI < 0)
        {
            FatalError << "Found undefined neighbour cellI for faceI " << faceI << endl << abort(FatalError);
        }
    }

    // Traverse boundary faces
    forAll (mesh.boundary(), patchI)
    {
        const polyPatch& pp = getPolyBoundaryMesh(mesh)[patchI];

        const label startI = mesh.boundary()[patchI].start();
        // const label endI = startI + mesh.boundary()[patchI].Cf().size();

        forAll (mesh.boundary()[patchI].Cf(), patchFaceI)
        {
            const label faceI = startI + patchFaceI;
            const label& cellI = pp.faceCells()[patchFaceI];
            if (cellI >= 0)
            {
                cellFaces[cellI].append(faceI);
            }
        }
    }

    return 0;
}

// Help function to check does a file exists on the system

bool fileExists
(
    const std::string& fileName
)
{
    std::ifstream file(fileName);
    return file.good();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Move internal mesh points to increase mesh quality"
    );

    argList::addOption
    (
        "time",
        "time",
        "Specify the time (default is latest)"
    );

    argList::addOption
    (
        "centroidalIters",
        "label",
        "Maximum number of centroidal smoothing iterations (default 1000)"
    );

    argList::addOption
    (
        "maxStepLength",
        "double",
        "Maximum absolute step length applied in smoothing (default 0.01)"
    );

    argList::addOption
    (
        "relStepFrac",
        "double",
        "Relative step scaling factor, which scales the local step length (default 0.5)"
    );

    argList::addOption
    (
        "edgeAngleConstraint",
        "bool",
        "Option to apply the minimum edge angle control constraint (default: true)"
    );

    argList::addOption
    (
        "faceAngleConstraint",
        "bool",
        "Option to apply the minimum and maximum face angle constraint (default: true)"
    );

    argList::addOption
    (
        "faceTwistConstraint",
        "bool",
        "Option to apply the face twisting constraint (default: true)"
    );

    argList::addOption
    (
        "minEdgeLength",
        "double",
        "Edge length below which edge points are frozen if edge length would decrease in smoothing (default 0.05)"
    );

    argList::addOption
    (
        "totalMinFreeze",
        "bool",
        "Makes minEdgeLength an absolute requirement, freezing short edges even if edge length would increase in smoothing (default false)"
    );

    argList::addOption
    (
        "minAngle",
        "double",
        "Face-face angle below which points are frozen (in degrees, default: 35)"
    );

    argList::addOption
    (
        "maxAngle",
        "double",
        "Face-face angle above which points are frozen (in degrees, default: 160)"
    );

    argList::addOption
    (
        "maxFaceTwistAngle",
        "double",
        "Maximum allowed angle for face twist (default: 15)"
    );

    argList::addOption
    (
        "layerMaxBlendingFraction",
        "double",
        "Maximum blending fraction to force prismatic boundary layer treatment on edges (default: 0.3)"
    );

    argList::addOption
    (
        "layerEdgeLength",
        "double",
        "Target thickness for first boundary layer (default: 0.05)"
    );

    argList::addOption
    (
        "layerExpansionRatio",
        "double",
        "The expansion ratio for the increase in boundary layer thickness (default: 1.3)"
    );

    argList::addOption
    (
        "minLayers",
        "label",
        "Number of outermost boundary layers that receive maximum blending (default: 1)"
    );

    argList::addOption
    (
        "maxLayers",
        "label",
        "Number of boundary layers affected by the boundary layer treatment (default: 4)"
    );

    argList::addOption
    (
        "layerPatches",
        "wordRe",
        "Specify single patch or multiple patches for the boundary layer treatment."
        " No patches are included by default."
        " For example 'walls' or '( stator \"rotor.*\" )'"
    );

    argList::addOption
    (
        "smoothingPatches",
        "wordRe",
        "Specify single patch or multiple patches for boundary point smoothing."
        " All patches are included by default."
        " For example 'walls' or '( stator \"rotor.*\" )'"
    );

    argList::addOption
    (
        "internalSmoothingBlendingFraction",
        "double",
        "Blending fraction for the projection of internal mesh point to boundary surface (default: 0)"
    );

    argList::addOption
    (
        "relTol",
        "double",
        "Relative tolerance for stopping the smoothing iterations (default: 0.02)"
    );

    argList::addOption
    (
        "writeInterval",
        "label",
        "Interval to write mesh during iterations (default value: Same as centroidalIters)"
    );

    #include "setRootCase.H"
    #include "createTime.H"

    const bool overwrite = args.optionFound("overwrite");

    // Handle time
    if (args.optionFound("time"))
    {
        if (args["time"] == "constant")
        {
            runTime.setTime(instant(0, "constant"), 0);
        }
        else
        {
            const scalar timeValue = args.optionRead<scalar>("time");
            runTime.setTime(instant(timeValue), 0);
        }
    }

    // Stop if deltaT is zero
    if (runTime.deltaTValue() < VSMALL)
    {
        FatalError
            << "Time step (deltaT) value " << runTime.deltaTValue()
            << " specified in controlDict is too small" << endl
            << abort(FatalError);
    }

    #ifdef OPENFOAM_ORG
        #include "createMesh.H"
    #else
        #include "createMeshNoClear.H"
    #endif

    const word oldInstance = mesh.pointsInstance();

    // Get patch ids for boundary layer treatment
    labelList layerPatchIds = getPatchIdsForOption(mesh, args, "layerPatches");
    if (layerPatchIds.size() > 0)
    {
        Info<< "Patches for boundary layer treatment: "
            << args["layerPatches"] << endl;
    }
    else
    {
        Info<< "Patches for boundary layer treatment: none"
            << endl;
    }

    // Add all patches as default for smoothing patches if nothing is
    // specified
    if (! args.optionFound("smoothingPatches"))
    {
        args.setOption("smoothingPatches", "(\".*\")");
    }

    labelList smoothingPatchIds = getPatchIdsForOption(mesh, args, "smoothingPatches");
    if (smoothingPatchIds.size() > 0)
    {
        Info<< "Patches for boundary point smoothing: "
            << args["smoothingPatches"] << endl;
    }
    else
    {
        Info<< "Patches for boundary point smoothing: none"
            << endl;
    }

    // Storage for shortest edge length for points
    scalarList minEdgeLengths(mesh.nPoints(), Zero);

    double meshMinEdgeLength;
    double meshMaxEdgeLength;
    double meshPerimeter;
    getMeshStats(mesh, minEdgeLengths, meshMinEdgeLength, meshMaxEdgeLength, meshPerimeter);

    // Default minimum edge length is smaller than the minimum edge
    // length from initial mesh to allow good boundary smoothing
    double minEdgeLength =
        args.optionLookupOrDefault("minEdgeLength", 0.2 * meshMinEdgeLength);

    double maxStepLength =
        // Use the original global limit for step length
        // args.optionLookupOrDefault("maxStepLength", 0.3 * minEdgeLength);

        // Use local step length control in constrainMaxStepLength()
        // by making maxStepLength very large (see issue #19)
        args.optionLookupOrDefault("maxStepLength", VGREAT);

    // if (maxStepLength > 0.5 * minEdgeLength)
    // {
    //     Info << "WARNING: The maximum allowed step length is more "
    //          << "than half of the minimum edge length! This may "
    //          << "cause unstability in smoothing." << endl << endl;
    // }

    double relStepFrac =
        args.optionLookupOrDefault("relStepFrac", 0.3);

    bool totalMinFreeze =
        args.optionLookupOrDefault("totalMinFreeze", false);

    double minAngle =
        args.optionLookupOrDefault("minAngle", 35.0);

    double maxAngle =
        args.optionLookupOrDefault("maxAngle", 160.0);

    double maxFaceTwistAngle =
        args.optionLookupOrDefault("maxFaceTwistAngle", 15.0);

    bool edgeAngleConstraint =
        args.optionLookupOrDefault("edgeAngleConstraint", true);

    bool faceAngleConstraint =
        args.optionLookupOrDefault("faceAngleConstraint", true);

    bool faceTwistConstraint =
        args.optionLookupOrDefault("faceTwistConstraint", true);

    double layerMaxBlendingFraction =
        args.optionLookupOrDefault("layerMaxBlendingFraction", 0.3);

    double layerEdgeLength =
        args.optionLookupOrDefault("layerEdgeLength", minEdgeLength);

    double layerExpansionRatio =
        args.optionLookupOrDefault("layerExpansionRatio", 1.3);

    label minLayers =
        args.optionLookupOrDefault("minLayers", 1);

    label maxLayers =
        args.optionLookupOrDefault("maxLayers", 4);

    double internalSmoothingBlendingFraction =
        args.optionLookupOrDefault("internalSmoothingBlendingFraction", 0.0);

    double relTol =
        args.optionLookupOrDefault("relTol", 0.01);

    label centroidalIters =
        args.optionLookupOrDefault("centroidalIters", 1000);

    label writeInterval =
        // args.optionLookupOrDefault("writeInterval", 5); // for debugging test cases
        args.optionLookupOrDefault("writeInterval", centroidalIters);

    // Absolute distance between points to consider points overlap
    const double distanceTolerance = REL_TOL * min(meshMinEdgeLength, layerEdgeLength);

    // Boundary point smoothing edge and surface meshes
    const string initEdgesFileString("constant/geometry/initEdges.obj");
    const string targetEdgesFileString("constant/geometry/targetEdges.obj");
    const string targetSurfacesFileString("constant/geometry/targetSurfaces.obj");

    const fileName initEdgesFileName(initEdgesFileString);
    const fileName targetEdgesFileName(targetEdgesFileString);
    const fileName targetSurfacesFileName(targetSurfacesFileString);

    // Print out applied parameter values
    Info << "Applying following parameter values in smoothing:" << endl;
    Info << "    centroidalIters        " << centroidalIters << endl;
    Info << "    relTol                 " << relTol << endl;
    Info << "    minEdgeLength          " << minEdgeLength << endl;
    Info << "    maxStepLength          " << maxStepLength << endl;
    Info << "    relStepFrac            " << relStepFrac << endl;
    Info << "    totalMinFreeze         " << totalMinFreeze << endl;

    if (edgeAngleConstraint)
    {
        Info << "    edgeAngleConstraint    true" << endl;
        Info << "    minAngle               " << minAngle << endl;
    }
    else
    {
        Info << "    edgeAngleConstraint    false (edge min angle quality constraint is NOT applied)" << endl;
    }

    if (faceAngleConstraint)
    {
        Info << "    faceAngleConstraint    true" << endl;
        Info << "    minAngle               " << minAngle << endl;
        Info << "    maxAngle               " << maxAngle << endl;
    }
    else
    {
        Info << "    faceAngleConstraint    false (face angle quality constraints are NOT applied)" << endl;
    }

    if (layerMaxBlendingFraction > SMALL)
    {
        Info << "    layerMaxBlendingFraction " << layerMaxBlendingFraction << endl;
        Info << "    layerEdgeLength          " << layerEdgeLength << endl;
        Info << "    layerExpansionRatio      " << layerExpansionRatio << endl;
        Info << "    minLayers                " << minLayers << endl;
        Info << "    maxLayers                " << maxLayers << endl;
    }
    else
    {
        Info << "    layerMaxBlendingFraction 0 (boundary layer treatment is NOT applied)" << endl;
    }

    Info << endl;

    // Storage for markers for internal points
    boolList isInternalPoint(mesh.nPoints(), false);
    const label nInternalPoints = findInternalMeshPoints(mesh, isInternalPoint);

    // Storage for number of edge hops to reach layer and free
    // boundaries for mesh points (for boundary layer treatment)
    labelList pointHopsToLayerBoundary(mesh.nPoints(), UNDEF_LABEL);
    labelList pointHopsToSmoothingBoundary(mesh.nPoints(), UNDEF_LABEL);

    // Storage for point normals (for boundary layer treatment)
    tmp<pointField> tPointNormals(new pointField(mesh.nPoints(), Zero));
    pointField& pointNormals = tPointNormals.ref();

    // Storage for neighbour point locations (for boundary layer treatment)
    tmp<pointField> tInnerNeighCoords(new pointField(mesh.nPoints(), UNDEF_VECTOR));
    pointField& innerNeighCoords = tInnerNeighCoords.ref();
    tmp<pointField> tOuterNeighCoords(new pointField(mesh.nPoints(), UNDEF_VECTOR));
    pointField& outerNeighCoords = tOuterNeighCoords.ref();

    // Storage for marking neighbour point being inside same processor
    // domain (for boundary layer treatment)
    boolList isInnerNeighInProc(mesh.nPoints(), false);
    boolList isOuterNeighInProc(mesh.nPoints(), false);

    // Storage for index map from point to neighbour point inside same
    // processor domain. One map points towards inner mesh, and
    // another map towards outer boundary. (for boundary layer treatment)
    labelList pointToInnerPointMap(mesh.nPoints(), UNDEF_LABEL);
    labelList pointToOuterPointMap(mesh.nPoints(), UNDEF_LABEL);

    // Boolean list for marking frozen points (points not allowed to
    // move during smoothing). This list is synced among processors.
    boolList isFrozenPoint(mesh.nPoints(), false);

    // Storage of different reasons for point freezing
    boolList isTooShortEdgePoint(mesh.nPoints(), false);
    boolList isTooSmallEdgeAnglePoint(mesh.nPoints(), false);
    boolList isTooLargeEdgeAnglePoint(mesh.nPoints(), false);
    boolList isTooSmallFaceAnglePoint(mesh.nPoints(), false);
    boolList isTooLargeFaceAnglePoint(mesh.nPoints(), false);
    boolList isTooTwistedFacePoint(mesh.nPoints(), false);

    // A list of point label lists to indicate cell sharing. Used in
    // aspectRatioSmoothing.
    Info << "Starting to build pointCellPoints (this may take some time)" << endl;
    labelListList pointCellPoints(mesh.nPoints());
    generatePointCellPoints(mesh, pointCellPoints);
    Info << "Done building pointCellPoints" << endl << endl;

    // Lists of all cell faces (includes both internal and boundary
    // faces) for all cells
    labelListList cellFaces(mesh.nCells());
    generateCellFaces(mesh, cellFaces);

    // Target edge mesh edge indices for feature edge points
    labelList closestEdgeIs;
    labelList closestNeighborEdgeIs;

    // Check prerequisites for carrying out boundary layer treatment
    bool doLayerTreatment = false;
    if ((layerPatchIds.size() > 0) and (layerMaxBlendingFraction > SMALL))
    {
        doLayerTreatment = true;
        Info << "Enabled boundary layer treatment" << endl << endl;
    }
    else
    {
        Info << "Boundary layer treatment is disabled. Either no layerPatches were specified or boundaryMaxBlendingFraction is zero" << endl << endl;
    }

    // IOLists for communication of isCornerPoint and
    // isFeatureEdgePoint between consequent runs.
    // Using labelIOList because there is no boolIOList.

    pointScalarField isCornerPointIO
    (
        IOobject
        (
            "isCornerPoint",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            true
        ),
        pointMesh::New(mesh),
        dimensionedScalar(dimless, 0)
    );

    pointScalarField isFeatureEdgePointIO
    (
        IOobject
        (
            "isFeatureEdgePoint",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            true
        ),
        pointMesh::New(mesh),
        dimensionedScalar(dimless, 0)
    );

    // Determine do the pointScalarFields contain classification data
    bool foundClassificationDataInFiles = false;
    const label nCorners = gMax(isCornerPointIO);
    const label nFeatureEdges = gMax(isFeatureEdgePointIO);

    if ((nCorners > 0) or (nFeatureEdges > 0))
    {
        foundClassificationDataInFiles = true;
        Info << "Found corners and feature edges in isCornerPoint and isFeatureEdgePoint files" << endl << endl;
    }
    else
    {
        Info << "Did not find corners and feature edges in isCornerPoint and isFeatureEdgePoint files" << endl << endl;
    }

    // Check prerequisites for carrying out boundary point smoothing
    bool doBoundarySmoothing = false;
    if ((fileExists(targetSurfacesFileString)) and
        ((fileExists(initEdgesFileString)) or (foundClassificationDataInFiles)) and
        (smoothingPatchIds.size() > 0))
    {
        doBoundarySmoothing = true;
        Info << "Enabled boundary point smoothing" << endl << endl;
    }
    else
    {
        Info << "Boundary point smoothing is disabled. Missing smoothingPatches, or one or both of files:" << endl
             << targetSurfacesFileString << endl
             << initEdgesFileString << endl << endl;
    }

    if ((doLayerTreatment) and (! doBoundarySmoothing))
    {
        Info << "WARNING: Boundary layer treatment will be done without boundary point smoothing. This can result in distorted boundary cells." << endl << endl;
    }

    // Objects for boundary point snapping to surfaces
    autoPtr<triSurface> surf(nullptr);
    autoPtr<triSurfaceSearch> searchSurfaces(nullptr);
    autoPtr<indexedOctree<treeDataTriSurface>> tree(nullptr);

    // Objects for boundary point snapping to feature edges
    autoPtr<edgeMesh> initEdges(nullptr);
    autoPtr<edgeMesh> targetEdges(nullptr);

    // Point classification lists
    boolList isConnectedToInternalPoint(mesh.nPoints(), false);
    boolList isFeatureEdgePoint(mesh.nPoints(), false);
    boolList isLayerSurfacePoint(mesh.nPoints(), false);
    boolList isSmoothingSurfacePoint(mesh.nPoints(), false);
    boolList isFrozenSurfacePoint(mesh.nPoints(), false);
    boolList isProcessorPoint(mesh.nPoints(), false);
    boolList isCornerPoint(mesh.nPoints(), false);
    boolList isSharpEdgePoint(mesh.nPoints(), false);

    // Storage for target corner point coordinates
    vectorList cornerPoints(mesh.nPoints(), UNDEF_VECTOR);

    // Storage for saving unique edge string indices of feature edges
    // for edges
    labelList targetEdgeStrings;

    // Storage for saving unique edge string indices of feature edges
    // for points
    labelList pointStrings(mesh.nPoints(), UNDEF_LABEL);

    // Preparations for boundary point smoothing
    if (doBoundarySmoothing)
    {
        // Target surface mesh, build search tree
        surf.reset(new triSurface(targetSurfacesFileName));
        Info << "Target surfaces file " << targetSurfacesFileName << " stats:" << endl;
        surf().writeStats(Info);
        Info << endl;

        searchSurfaces.reset(new triSurfaceSearch(surf));
        tree.reset(new indexedOctree<treeDataTriSurface>(searchSurfaces().tree()));

        // Initial and target feature edge meshes
        initEdges.reset(new edgeMesh(initEdgesFileName));
        Info << "Initial feature edges file " << initEdgesFileName << " stats:" << endl;
        initEdges().writeStats(Info);
        Info << endl;

        if (fileExists(targetEdgesFileString))
        {
            targetEdges.reset(new edgeMesh(targetEdgesFileName));
            Info << "Target feature edges file " << targetEdgesFileName << " stats:" << endl;
            targetEdges().writeStats(Info);
        }
        else
        {
            targetEdges.reset(new edgeMesh(initEdgesFileName));
            Info << "WARNING: Initial feature edges will be used also as target edges, because" << endl

            << "did not find file " << targetEdgesFileString << "." << endl << endl;
        }

        // Check sanity of edge meshes
        Info << "Checking initial edge mesh sanity" << endl;
        checkEdgeMeshSanity(initEdges, meshMinEdgeLength, meshPerimeter, 0.5);
        Info << "Checking target edge mesh sanity" << endl;
        checkEdgeMeshSanity(targetEdges, meshMinEdgeLength, meshPerimeter, 10.0);

        // Generate indices for target edge mesh edge strings
        Info << endl << "Starting to build targetEdgeStrings (this may take a while)" << endl;
        findEdgeMeshStrings(targetEdgeStrings, targetEdges);
        Info << endl;
    }
    else
    {
        // Initialize empty edge mesh, to avoid issues in
        // classifyBoundaryPoints()
        initEdges.reset(new edgeMesh());
        targetEdges.reset(new edgeMesh());
    }

    const label nPoints = returnReduce(mesh.nPoints(), sumOp<label>());
    Info << "Mesh includes a total of " << nPoints << " points:" << endl
         << "  - " << nInternalPoints << " internal (non-boundary) points" << endl
         << "  - " << nPoints - nInternalPoints << " boundary points" << endl
         << "Mesh minimum edge length = " << meshMinEdgeLength << endl
         << "Mesh maximum edge length = " << meshMaxEdgeLength << endl
         << "Distance tolerance = " << distanceTolerance << endl << endl;

    // Classify boundary points and find target corner points for feature edge snapping
    classifyBoundaryPoints
    (
        mesh,
        initEdges,
        targetEdges,
        layerPatchIds,
        smoothingPatchIds,
        isInternalPoint,
        isProcessorPoint,
        isConnectedToInternalPoint,
        isFeatureEdgePoint,
        isFeatureEdgePointIO,
        isCornerPoint,
        isCornerPointIO,
        foundClassificationDataInFiles,
        cornerPoints,
        isLayerSurfacePoint,
        isSmoothingSurfacePoint,
        isFrozenSurfacePoint,
        targetEdgeStrings,
        doBoundarySmoothing,
        distanceTolerance
    );

    // Preparations for optional smoothing and treatment
    if ((doBoundarySmoothing) or (doLayerTreatment))
    {
        calculatePointHopsToBoundary(mesh, layerPatchIds, isInternalPoint, isConnectedToInternalPoint, pointHopsToLayerBoundary, maxLayers + 1);
        calculatePointHopsToBoundary(mesh, smoothingPatchIds, isInternalPoint, isConnectedToInternalPoint, pointHopsToSmoothingBoundary, 2);
        calculateBoundaryPointNormals(mesh, isInternalPoint, pointNormals, isSharpEdgePoint);
        propagateOuterNeighInfo(mesh, isInternalPoint, isLayerSurfacePoint, isOuterNeighInProc, pointToOuterPointMap, pointNormals, pointHopsToLayerBoundary, maxLayers + 1);
        propagateInnerNeighInfo(mesh, isSmoothingSurfacePoint, isConnectedToInternalPoint, isInnerNeighInProc, pointToInnerPointMap, pointHopsToSmoothingBoundary);

        forAll (mesh.points(), pointI)
        {
            if (isSharpEdgePoint[pointI] == true)
            {
                Pout << "WARNING: Froze a sharp boundary edge point which is not on a feature edge: pointI " << pointI << " at " << mesh.points()[pointI] << endl;
            }
        }

        closestEdgeIs.setSize(mesh.nPoints(), UNDEF_LABEL);
        closestNeighborEdgeIs.setSize(mesh.nPoints(), UNDEF_LABEL);
    }

    // Find target edge string indices for points (used in feature
    // edge snapping)
    if (doBoundarySmoothing)
    {
        forAll(mesh.points(), pointI)
        {
            if (! isFeatureEdgePoint[pointI])
            {
                continue;
            }

            point dummyPoint;
            label dummy, pointStringI, closestEdgeI, closestNeighborEdgeI;
            findClosestEdgeInfo(mesh.points()[pointI], targetEdges, labelList(), -1, targetEdgeStrings, distanceTolerance, dummyPoint, closestEdgeI, pointStringI, dummy, closestNeighborEdgeI);
            pointStrings[pointI] = pointStringI;
            closestEdgeIs[pointI] = closestEdgeI;
            closestNeighborEdgeIs[pointI] = closestNeighborEdgeI;
        }
    }


    // Carry out smoothing iterations
    // ------------------------------

    bool stopIteration = false;

    for (label i = 0; i < centroidalIters; ++i)
    {
        // Info << "Starting iteration " << i << endl;

        // Reset frozen points
        forAll(isFrozenPoint, pointI)
            isFrozenPoint[pointI] = false;

        // Recalculate point normals
        calculateBoundaryPointNormals(mesh, isInternalPoint, pointNormals, isSharpEdgePoint);

        // Update local min edge lengths
        getMeshStats(mesh, minEdgeLengths, meshMinEdgeLength, meshMaxEdgeLength, meshPerimeter);

        // Calculate new point locations using centroidal smoothing
        tmp<pointField> tCentroidalPoints = centroidalSmoothing(mesh, isInternalPoint, doBoundarySmoothing);
        pointField& centroidalPoints = tCentroidalPoints.ref();

        // Constrain absolute length of jump to new coordinates, to stabilize smoothing
        // constrainMaxStepLength(mesh, centroidalPoints, maxStepLength, relStepFrac, minEdgeLengths);

        // Blend centroidal points with points from aspect ratio smoothing
        tmp<pointField> tNewPoints = aspectRatioSmoothing(mesh, isInternalPoint, centroidalPoints, pointCellPoints, distanceTolerance);
        pointField& newPoints = tNewPoints.ref();

        // Constrain absolute length of jump to new coordinates, to stabilize smoothing
        constrainMaxStepLength(mesh, newPoints, maxStepLength, relStepFrac, minEdgeLengths);

        // Optional boundary layer treatment
        if (doLayerTreatment)
        {
            // Update neighbour coordinates and synchronize among processors
            updateNeighCoords(mesh, isOuterNeighInProc, pointToOuterPointMap, outerNeighCoords);
            // Blend orthogonal and centroidal coordinates to newPoints
            blendWithOrthogonalPoints
            (
                 mesh,
                 newPoints,
                 isInternalPoint,
                 pointHopsToLayerBoundary,
                 pointNormals,
                 outerNeighCoords,
                 layerMaxBlendingFraction,
                 layerEdgeLength,
                 layerExpansionRatio,
                 minLayers,
                 maxLayers + 1  // +1 for correct number of layers
            );

            // Constrain absolute length of jump to new coordinates, to stabilize smoothing
            constrainMaxStepLength(mesh, newPoints, maxStepLength, relStepFrac, minEdgeLengths);
        }

        if (doBoundarySmoothing)
        {
            // Update neighbour coordinates and synchronize among processors
            updateNeighCoords(mesh, isInnerNeighInProc, pointToInnerPointMap, innerNeighCoords);
            // Project boundary points
            projectBoundaryPointsToEdgesAndSurfaces
            (
                mesh,
                newPoints,
                pointNormals,
                isInternalPoint,
                isSmoothingSurfacePoint,
                isFeatureEdgePoint,
                isCornerPoint,
                cornerPoints,
                targetEdges,
                surf,
                tree,
                meshMinEdgeLength,
                targetEdgeStrings,
                pointStrings,
                isSharpEdgePoint,
                distanceTolerance,
                closestEdgeIs,
                closestNeighborEdgeIs,
                isFrozenPoint
            );

            // Constrain absolute length of jump to new coordinates, to stabilize smoothing
            // constrainMaxStepLength(mesh, newPoints, maxStepLength, relStepFrac, minEdgeLengths);

            // Use the locations of first cell layer points for
            // projecting points to boundary surfaces
            projectPrismaticInternalPointsToSurfaces
            (
                mesh,
                newPoints,
                pointHopsToSmoothingBoundary,
                pointNormals,
                isSmoothingSurfacePoint,
                isConnectedToInternalPoint,
                isFeatureEdgePoint,
                isCornerPoint,
                pointToInnerPointMap,
                innerNeighCoords,
                internalSmoothingBlendingFraction,
                isSharpEdgePoint
            );

            // Constrain absolute length of jump to new coordinates, to stabilize smoothing
            constrainMaxStepLength(mesh, newPoints, maxStepLength, relStepFrac, minEdgeLengths);
        }

        // Avoid shortening of short edge length
        restrictEdgeShortening(mesh, newPoints, minEdgeLength, totalMinFreeze, isFrozenPoint, isTooShortEdgePoint);

        if (edgeAngleConstraint)
        {
            // Restrict deterioration of edge-edge angles
            restrictEdgeAngleDeterioration(mesh, newPoints, minAngle, maxAngle, isInternalPoint, isFrozenPoint, isTooSmallEdgeAnglePoint, isTooLargeEdgeAnglePoint);
        }

        if (faceAngleConstraint)
        {
            // Restrict deterioration of face-face angles
            restrictFaceAngleDeterioration(mesh, cellFaces, newPoints, minAngle, maxAngle, isFrozenPoint, isTooSmallFaceAnglePoint, isTooLargeFaceAnglePoint);
        }

        if (faceTwistConstraint)
        {
            // Restrict face twisting
            restrictFaceTwistDeterioration(mesh, newPoints, maxFaceTwistAngle, isFrozenPoint, isTooTwistedFacePoint, distanceTolerance);
        }

        // Freeze boundary points which are not to be smoothened
        forAll(newPoints, pointI)
        {
            if ((! isInternalPoint[pointI]) and (! isSmoothingSurfacePoint[pointI]))
            {
                isFrozenPoint[pointI] = true;
            }
        }

        // Synchronize and combine the list of frozen points
        syncPL(isFrozenPoint, orEqOp<bool>(), false);
        syncPL(isTooShortEdgePoint, orEqOp<bool>(), false);
        syncPL(isTooSmallEdgeAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooLargeEdgeAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooSmallFaceAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooLargeFaceAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooTwistedFacePoint, orEqOp<bool>(), false);

        // Restore original coordinates for all frozen points
        forAll(newPoints, pointI)
        {
            if (isFrozenPoint[pointI])
            {
                newPoints[pointI] = mesh.points()[pointI];
            }
        }

        // Print iteration, statistics and residual
        const double res = calculateResidual(mesh, newPoints, isInternalPoint, maxStepLength, relStepFrac, minEdgeLengths);

        Info << "Smoothing iteration=" << (i + 1)
             << " nFrozenPoints=" << countAndReduceTrues(isFrozenPoint)
             << " (SE=" << countAndReduceTrues(isTooShortEdgePoint)
             << ",SEA=" << countAndReduceTrues(isTooSmallEdgeAnglePoint)
             << ",LEA=" << countAndReduceTrues(isTooLargeEdgeAnglePoint)
             << ",SFA=" << countAndReduceTrues(isTooSmallFaceAnglePoint)
             << ",LFA=" << countAndReduceTrues(isTooLargeFaceAnglePoint)
             << ",TF=" << countAndReduceTrues(isTooTwistedFacePoint)
             << ") residual=" << res
             << endl;

        // Push coordinates to mesh
        mesh.movePoints(tNewPoints);

        if (res < relTol)
        {
            Info << "Residual reached relTol, stopping." << endl;
            stopIteration = true;
        }

        if (i == (centroidalIters - 1))
        {
            Info << "Maximum centroidalIters reached, stopping." << endl;
            stopIteration = true;
        }

        // Increase time
        runTime++;

        if ((stopIteration) or ((((i + 1) % writeInterval) == 0) and (i > 0)))
        {
            // Save mesh
            if (overwrite)
            {
                mesh.setInstance(oldInstance);
            }

            // Set the precision of the points data to 10
            IOstream::defaultPrecision(max(10u, IOstream::defaultPrecision()));

            Info << "Writing new mesh to time " << runTime.name()
                 << endl << endl;

            mesh.write();

            // Save pointFields for debugging
            writeBoolListAsPointField(mesh, runTime, isFrozenPoint ,"isFrozenPoint");
            writeBoolListAsPointField(mesh, runTime, isFeatureEdgePoint ,"isFeatureEdgePoint");
            writeBoolListAsPointField(mesh, runTime, isCornerPoint ,"isCornerPoint");
            writeBoolListAsPointField(mesh, runTime, isSharpEdgePoint ,"isSharpEdgePoint");
            writeBoolListAsPointField(mesh, runTime, isTooShortEdgePoint, "isTooShortEdge");
            writeBoolListAsPointField(mesh, runTime, isTooSmallEdgeAnglePoint, "isTooSmallEdgeAngle");
            writeBoolListAsPointField(mesh, runTime, isTooLargeEdgeAnglePoint, "isTooLargeEdgeAngle");
            writeBoolListAsPointField(mesh, runTime, isTooSmallFaceAnglePoint, "isTooSmallFaceAngle");
            writeBoolListAsPointField(mesh, runTime, isTooLargeFaceAnglePoint, "isTooLargeFaceAngle");
            writeBoolListAsPointField(mesh, runTime, isTooTwistedFacePoint, "isTooTwistedFace");
            writeBoolListAsPointField(mesh, runTime, isLayerSurfacePoint, "isLayerSurfacePoint");
            writeBoolListAsPointField(mesh, runTime, isSmoothingSurfacePoint, "isSmoothingSurfacePoint");
            writeBoolListAsPointField(mesh, runTime, isInternalPoint, "isInternalPoint");
        }

        if (stopIteration)
        {
            break;
        }
    }

    Info<< "ClockTime = "
        << runTime.elapsedClockTime() << " s." << endl;

    Info << endl << "End" << endl;

    return 0;
}

// ************************************************************************* //
