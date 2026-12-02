#!/bin/bash
while ! grep -q DONE t3.log; do sleep 10; done
py -3.11 -u t3b.py > t3b.log 2>&1
py -3.11 -u t4a.py > t4a.log 2>&1
py -3.11 -u t4d.py > t4d.log 2>&1
echo CHAIN1DONE > chain1.done
