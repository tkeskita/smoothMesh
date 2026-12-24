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

#endif
