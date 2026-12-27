#!/bin/sh
set -e
cd "$(dirname "$0")"
nice -n 10 python3 solve127.py
nice -n 10 python3 alt127.py
nice -n 10 python3 verify.py
