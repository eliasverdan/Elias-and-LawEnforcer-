#!/bin/bash
py -3.11 -u t4a2.py > t4a2.log 2>&1
py -3.11 -u t4d.py > t4d.log 2>&1
py -3.11 -u t4c.py > t4c.log 2>&1
py -3.11 -u t3b2.py > t3b2.log 2>&1
echo done > chainA.done
