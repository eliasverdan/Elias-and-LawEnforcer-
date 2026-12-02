#!/bin/bash
while [ ! -f chain3.done ]; do sleep 10; done
py -3.11 -u t3b2.py > t3b2.log 2>&1
echo CHAIN4DONE > chain4.done
