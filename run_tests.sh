#!/bin/bash

# options for testing
do_parallel="yes"
do_serial="yes"
do_checkmesh="yes"

# First test that OpenFOAM commands are available
which surfaceFeatureExtract &> /dev/null
retVal=$?
if [ $retVal -ne 0 ]; then
    echo "Could not find OpenFOAM command surfaceFeatureExtract, exiting. OpenFOAM is probably not sourced correctly?"
    exit 1
fi

# Stop execution of bash script at a variety of error scenarios
set -Eeuo pipefail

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
  echo "=========================="
  echo "Running $1"
  echo "=========================="
  echo ""
  cd $1
  folder=`pwd`

  if [ "$do_parallel" = "yes" ]; then
    echo "Running run_parallel at $folder"
    ./run_parallel | tee log.run_parallel
    if [ "$do_checkmesh" = "yes" ]; then
      echo "grepped checkMesh errors (if any):"
      mpirun -np 3 checkMesh -parallel -allGeometry -allTopology | tee log.checkMesh_parallel
      # Reconstruct and prepare for point location comparison
      reconstructPar -latestTime
      latestTime=`foamListTimes -latestTime`
      mv ${latestTime} ${latestTime}_reconstructed
    fi
  fi

  if [ "$do_serial" = "yes" ]; then
    echo "Running run_serial at $folder"
    ./run_serial | tee log.run_serial
    if [ "$do_checkmesh" = "yes" ]; then
      echo "grepped checkMesh errors (if any):"
      checkMesh -allGeometry -allTopology | tee log.checkMesh_serial
    fi
  fi

  # Point location comparison
  if [ "$do_serial" = "yes" ] && [ "$do_parallel" = "yes" ]; then
    echo "Calculating parallel vs. serial point differences for $1..."
    python3 ../../max_point_diff.py ${latestTime}/polyMesh/points ${latestTime}_reconstructed/polyMesh/points | tee log.max_point_diff
    sleep 5 # To ease progress follow-up by human
  fi
  cd ..
}

# Tests
do_test "testcase"
do_test "testcase2"
do_test "testcase3"
do_test "testcase4"
do_test "testcase5"
do_test "testcase6"
do_test "testcase7"
do_test "testcase8"

echo "Test runs completed"
cd ..
