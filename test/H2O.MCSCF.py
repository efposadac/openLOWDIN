#!/usr/bin/env python
#The corresponding input file is testName.lowdin
#The functions setReferenceValues and getTestValues are specific for this test
#The common procedures are found in lowdinTestFunctions.py
import sys
import lowdinTestFunctions as test
def setReferenceValues():
    refValues = {
"HF energy" : [-74.963681398260,1E-8],
"E_SCI+PT2" : [-75.013764411383,1E-5],
"FINAL MCSCF Energy" : [-75.013764411383,1E-5],
}
    return refValues

def getTestValues(testValues,testName):
    testValues["HF energy"] = test.getSCFTotalEnergy(testName)
    testValues["E_SCI+PT2"] = test.getSCIPT2Energy(testName)
    testValues["FINAL MCSCF Energy"] = test.getFinalMCSCFEnergy(testName)
    return

if __name__ == '__main__':
    testName = sys.argv[0][:-3]
    test.performTest(testName,setReferenceValues,getTestValues)
