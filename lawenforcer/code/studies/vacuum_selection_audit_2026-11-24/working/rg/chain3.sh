#!/bin/bash
while [ ! -f chain2.done ]; do sleep 10; done
py -3.11 -u t3c.py > t3c.log 2>&1
py -3.11 -u t5.py > t5.log 2>&1
echo CHAIN3DONE > chain3.done
