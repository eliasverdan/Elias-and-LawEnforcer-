#!/bin/bash
while [ ! -f chainC.done ]; do sleep 5; done
py -3.11 -u t4d2.py > t4d2.log 2>&1
echo done > chainD.done
