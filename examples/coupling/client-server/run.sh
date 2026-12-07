#!/bin/sh
# Runs the client-server example: the server and the client as two MPI jobs
# of one rank each, started together. Prints both outputs and fails if either
# program fails.
#
# usage: run.sh [<server> <client> [<mpiexec> [<mpiexec options>...]]]
# (by default ./client_server_server, ./client_server_client and mpiexec)
server=${1:-./client_server_server}
client=${2:-./client_server_client}
mpiexec=${3:-mpiexec}
if [ $# -ge 3 ]; then shift 3; else shift $#; fi

# The coupler exchanges through ADIOS2 files in the current directory: remove
# those of an earlier run.
rm -rf ./*.bp ./*.sst

"$mpiexec" "$@" -n 1 "$server" > server.log 2>&1 &
server_pid=$!
"$mpiexec" "$@" -n 1 "$client" > client.log 2>&1
client_status=$?
# a client that failed leaves the server waiting
if [ $client_status -ne 0 ]; then kill $server_pid 2> /dev/null; fi
wait $server_pid
server_status=$?

echo "---- server"; cat server.log
echo "---- client"; cat client.log
[ $server_status -eq 0 ] && [ $client_status -eq 0 ]
