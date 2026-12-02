#!/bin/bash
while [ ! -f chain1.done ]; do sleep 10; done
py -3.11 -u t4c.py > t4c.log 2>&1
py -3.11 -u t4b.py > t4b.log 2>&1
echo CHAIN2DONE > chain2.done
