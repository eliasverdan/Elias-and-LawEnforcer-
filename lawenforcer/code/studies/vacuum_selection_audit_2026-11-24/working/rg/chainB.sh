#!/bin/bash
while [ ! -f chainA.done ]; do sleep 10; done
py -3.11 -u t4b.py > t4b.log 2>&1
py -3.11 -u t3c.py > t3c.log 2>&1
py -3.11 -u t5.py > t5.log 2>&1
echo done > chainB.done
