#!/bin/bash

# First test that OpenFOAM commands are available
which surfaceFeatureExtract &> /dev/null
retVal=$?
if [ $retVal -ne 0 ]; then
    echo "Could not find OpenFOAM command surfaceFeatureExtract, exiting. OpenFOAM is probably not sourced correctly?"
    exit 1
fi

# Stop at errors
# set -e

# Clean up test folder and initialize
test_folder="./run_tests"
echo "Removing $test_folder"
rm -rf $test_folder
echo "Populating $test_folder"
mkdir $test_folder
cp -rv testcase* $test_folder &> /dev/null
cd $test_folder

# Function for the tests
function do_test() {
  cd $1
  folder=`pwd`

  echo "Running run_parallel at $folder"
  ./run_parallel | tee log.run_parallel
  echo "grepped checkMesh errors (if any):"
  mpirun -np 3 checkMesh -parallel -allGeometry -allTopology | tee log.checkMesh_parallel

  echo "Running run_serial at $folder"
  ./run_serial | tee log.run_serial
  echo "grepped checkMesh errors (if any):"
  checkMesh -allGeometry -allTopology | tee log.checkMesh_serial

  cd ..
}

# Tests
do_test "testcase"
set -e
do_test "testcase2"
do_test "testcase3"
do_test "testcase4"
do_test "testcase5"
do_test "testcase6"
do_test "testcase7"
do_test "testcase8"

echo "Test runs completed"
cd ..
