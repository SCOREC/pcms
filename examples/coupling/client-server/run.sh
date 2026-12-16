#!/bin/sh
server=${1:-./client_server_server}
client=${2:-./client_server_client}
mpiexec=${3:-mpiexec}
if [ $# -ge 3 ]; then shift 3; else shift $#; fi

rm -rf ./client_server_c2s.bp ./client_server_s2c.bp

"$mpiexec" "$@" -n 1 "$server" > server.log 2>&1 &
server_pid=$!
"$mpiexec" "$@" -n 1 "$client" > client.log 2>&1
client_status=$?
if [ $client_status -ne 0 ]; then kill $server_pid 2> /dev/null; fi
wait $server_pid
server_status=$?

echo "---- server"; cat server.log
echo "---- client"; cat client.log
[ $server_status -eq 0 ] && [ $client_status -eq 0 ]
