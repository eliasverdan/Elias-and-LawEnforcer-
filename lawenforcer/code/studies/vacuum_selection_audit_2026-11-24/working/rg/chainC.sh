#!/bin/bash
py -3.11 -u t4c.py > t4c.log 2>&1
py -3.11 -u t4d.py > t4d.log 2>&1
py -3.11 -u t6.py > t6.log 2>&1
echo done > chainC.done
