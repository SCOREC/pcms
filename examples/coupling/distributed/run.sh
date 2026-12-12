#!/bin/sh
# Runs the coupling/distributed example: the server on 4 ranks and the client
# on 2, as two MPI jobs started together. Prints both outputs and fails if
# either program fails; a program that fails leaves its partner waiting, so
# the partner is stopped.
#
# usage: run.sh [<server> <client> [<mpiexec> [<-n flag> [<mpiexec options>...]]]]
# (by default ./coupling_distributed_server, ./coupling_distributed_client,
# mpiexec and -n)
server=${1:-./coupling_distributed_server}
client=${2:-./coupling_distributed_client}
mpiexec=${3:-mpiexec}
n=${4:--n}
if [ $# -ge 4 ]; then shift 4; else shift $#; fi

# The coupler exchanges through two ADIOS2 BP4 streams in the current
# directory: remove those of an earlier run of this example, and nothing else.
rm -rf ./coupling_distributed_c2s.bp ./coupling_distributed_s2c.bp

"$mpiexec" "$n" 4 "$@" "$server" > server.log 2>&1 &
server_pid=$!
"$mpiexec" "$n" 2 "$@" "$client" > client.log 2>&1 &
client_pid=$!

# Wait for the first to end; if it failed, stop the other.
while kill -0 $server_pid 2> /dev/null && kill -0 $client_pid 2> /dev/null; do
  sleep 0.1
done
if ! kill -0 $server_pid 2> /dev/null; then
  wait $server_pid
  server_status=$?
  [ $server_status -ne 0 ] && kill $client_pid 2> /dev/null
  wait $client_pid
  client_status=$?
else
  wait $client_pid
  client_status=$?
  [ $client_status -ne 0 ] && kill $server_pid 2> /dev/null
  wait $server_pid
  server_status=$?
fi

echo "---- server"; cat server.log
echo "---- client"; cat client.log
[ $server_status -eq 0 ] && [ $client_status -eq 0 ]
