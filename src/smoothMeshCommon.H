/*---------------------------------------------------------------------------*\
Library
    Common definitions

Description
    Common definitions for source files

\*---------------------------------------------------------------------------*/

#ifndef smoothMeshCommon_H
#define smoothMeshCommon_H

// Macros for value definitions
#define UNDEF_LABEL -1
#define UNDEF_VECTOR vector(GREAT, GREAT, GREAT)
#define ZERO_VECTOR vector(0, 0, 0)
#define ZERO 0.0

// General safety factors or tolerances
#define REL_TOL 1e-3
#define ABS_TOL 1e-6

// Boolean for developer mode. Set to false to use bleeding edge
// work in progress features.
// #define USE_STABLE_FEATURES_ONLY true

// #include <typeinfo>
// Typeinfo is needed only for getting types while debugging, for example:
// Info << "Type is " << typeid(x).name() << endl;
// Use terminal command like this to demangle the mangled name:
// c++filt -t N4Foam4faceE

// #include "smoothMeshCommon.C"

using namespace Foam;

// Help functions to get the polyBoundaryMesh of a mesh. The access function
// polyMesh::boundaryMesh() was renamed to polyMesh::boundary() in
// OpenFOAM.org v14. The first version is used if boundaryMesh() exists.

template<class MeshType>
auto getPolyBoundaryMesh(const MeshType& mesh, int)
 -> decltype(mesh.boundaryMesh())
{
    return mesh.boundaryMesh();
}

template<class MeshType>
const polyBoundaryMesh& getPolyBoundaryMesh(const MeshType& mesh, long)
{
    return mesh.boundary();
}

inline const polyBoundaryMesh& getPolyBoundaryMesh(const polyMesh& mesh)
{
    return getPolyBoundaryMesh(mesh, 0);
}


// Macro for calling syncPointList

#define syncPL(argList, argEqOp, argNullValue)  \
syncTools::syncPointList                        \
(                                               \
    mesh,                                       \
    argList,                                    \
    argEqOp,                                    \
    argNullValue                                \
);


// Help function to count number of true values in boolList

int countTrues
(
    const boolList& bList
)
{
    int n = 0;

    forAll (bList, i)
    {
        if (bList[i] == true)
        {
            ++n;
        }
    }

    return n;
}


// Help function to count and combine number of trues in boolList
// across processors

int countAndReduceTrues
(
    const boolList& bList
)
{
    int n = countTrues(bList);
    return returnReduce(n, sumOp<label>());
}


// Help function to export boolList representing a point property
// as a pointField for e.g. visualization in Paraview

int writeBoolListAsPointField
(
    const fvMesh& mesh,
    const Time& runTime,
    const boolList& bList,
    const string fileName
)
{
    pointScalarField tempPointFieldIO
    (
        IOobject
        (
            fileName,
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        pointMesh::New(mesh),
        dimensionedScalar(dimless, 0)
    );

    forAll (mesh.points(), pointI)
    {
        tempPointFieldIO[pointI] = bList[pointI];
    }

    tempPointFieldIO.write();

    return 0;
}

// Help function for syncVecList to find and set next vector value
// ready not existing in global vector list for all mesh points

int updateNextSyncVec
(
    const fvMesh& mesh,
    const List<vectorList>& localVecs,
    vectorList& syncVecs,
    const List<vectorList>& globalVecs
)
{
    forAll (mesh.points(), pointI)
    {
        // Default initialization: nothing to synchronize
        syncVecs[pointI] = UNDEF_VECTOR;

        const vectorList& globals = globalVecs[pointI];
        const vectorList& locals = localVecs[pointI];

        forAll(locals, localI)
        {
            const vector vec = locals[localI];

            // Write vector to syncVecs if it's not already in globals
            if (findIndex(globals, vec) == -1)
            {
                syncVecs[pointI] = vec;
                break;
            }
        }
    }

    return 0;
}


// Help function for syncVecList to count number of vector entries not
// yet in globals list for all mesh points.

int countRemainingVecs
(
    const fvMesh& mesh,
    const List<vectorList>& localVecs,
    const List<vectorList>& globalVecs,
    labelList& ns
)
{
    forAll (mesh.points(), pointI)
    {
        // Default initialization: nothing to synchronize
        ns[pointI] = 0;

        const vectorList& globals = globalVecs[pointI];
        const vectorList& locals = localVecs[pointI];

        forAll(locals, localI)
        {
            const vector vec = locals[localI];

            if (findIndex(globals, vec) == -1)
            {
                ns[pointI] = locals.size() - localI;
                break;
            }
        }
    }

    return 0;
}


// Function to synchronize a local list of vectors at mesh points
// among parallel processes, to produce a global lists of unique vectors
// at mesh points. List elements are assumed to be ordered in
// smallest-by-component order. Global list length can be limited to
// maxSize. if maxSize is UNDEF_LABEL, then all local values are
// merged into global lists.

int syncVecList
(
    const fvMesh& mesh,
    const List<vectorList>& localVecs,
    List<vectorList>& globalVecs,
    const label maxSize
)
{
    // Empty the globalVecs lists
    forAll(globalVecs, i)
    {
        globalVecs[i].clear();
    }

    // Work vector for synchronization of one vector value
    vectorList syncVecs(mesh.nPoints(), UNDEF_VECTOR);

    // Number of local elements remaining to be synchronized for points
    labelList ns(mesh.nPoints(), UNDEF_LABEL);

    // Maximum number of local elements remaining to be synchronized
    label nRemaining = max(maxSize, 1);

    // Synchronization iteration counter
    label nIter = 0;

    while (nRemaining > 0)
    {
        // Find and synchronize next unsynced vector for mesh points
        updateNextSyncVec(mesh, localVecs, syncVecs, globalVecs);
        syncPL(syncVecs, minMagSqrEqOp<vector>(), UNDEF_VECTOR);

        // add synced vals to global lists
        forAll (syncVecs, i)
        {
            globalVecs[i].append(syncVecs[i]);
        }

        // Update the count of remaining items
        countRemainingVecs(mesh, localVecs, globalVecs, ns);

        if (maxSize > 0)
        {
            --nRemaining;
        }
        else
        {
            nRemaining = returnReduce(max(ns), maxOp<label>());
        }

        ++nIter;
    }

    return 0;
}


// Help function to project point orthogonally to a plane

point projectPointToPlane
(
    const point p,
    const point planePoint,
    const vector normalVec,
    const double distanceTolerance
)
{
    if (mag(p - planePoint) < distanceTolerance)
    {
        FatalError << "Point " << p << " and plane point " << planePoint << " are too close to each other" << endl << abort(FatalError);
    }

    const double c1 = (p - planePoint) & normalVec;

    // Return point p if the projected distance is minimal
    if (fabs(c1) < distanceTolerance)
    {
        return p;
    }

    const vector target = p - c1 * normalVec;
    return target;
}


// Help function to get face normal vector for internal or boundary
// faces. This is needed because boundary face info must be accessed
// through patches.

vector getNf
(
    const fvMesh& mesh,
    const label faceI
)
{
    if (faceI < 0)
    {
        FatalError << "Negative faceI " << faceI << endl << abort(FatalError);
    }

    // Internal face normal
    const label firstBoundaryFaceI = mesh.boundaryMesh()[0].start();
    if (faceI < firstBoundaryFaceI)
    {
        return mesh.Sf()[faceI] / mesh.magSf()[faceI];
    }

    // Boundary face normal
    forAll(mesh.boundaryMesh(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];
        const label startI = patch.start();
        const label endI = startI + patch.size() - 1;

        if ((faceI >= startI) and (faceI <= endI))
        {
            const label patchFaceI = faceI - startI;
            const vector Sf = patch.Sf()[patchFaceI];
            const vector nf = -Sf / patch.magSf()[patchFaceI];
            return nf;
        }
    }

    FatalError << "Did not find faceI " << faceI << endl << abort(FatalError);

    return ZERO_VECTOR;
}


// Help function to get face center coordinates for internal or
// boundary faces. This is needed because boundary face info must be
// accessed through patches.

vector getCf
(
    const fvMesh& mesh,
    const label faceI
)

{
    if (faceI < 0)
    {
        FatalError << "Negative faceI " << faceI << endl << abort(FatalError);
    }

    // Internal face center
    const label firstBoundaryFaceI = mesh.boundaryMesh()[0].start();
    if (faceI < firstBoundaryFaceI)
    {
        return mesh.Cf()[faceI];
    }

    // Boundary face center
    forAll(mesh.boundaryMesh(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];
        const label startI = patch.start();
        const label endI = startI + patch.size() - 1;

        if ((faceI >= startI) and (faceI <= endI))
        {
            const label patchFaceI = faceI - startI;
            return patch.Cf()[patchFaceI];
        }
    }

    FatalError << "Did not find faceI " << faceI << endl << abort(FatalError);

    return UNDEF_VECTOR;
}

#endif
