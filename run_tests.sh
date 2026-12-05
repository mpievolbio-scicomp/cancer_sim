#!/bin/sh

OWD=$PWD
TESTDIR=$PWD/test
TEST="casim_test"

cd "$TESTDIR" || exit 1

timestamp=$(date +%FT%T)
LOG="${OWD}/${TEST}@${timestamp}.log"

python "$TEST.py" -v > "$LOG" 2>&1
TEST_STATUS=$?
cat "$LOG"

echo "\n"
echo "Ran $TEST.py in $TESTDIR.\nLog went to $LOG."
echo "\n"

exit "$TEST_STATUS"
