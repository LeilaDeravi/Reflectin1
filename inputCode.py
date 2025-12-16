import os
import settingCode

# Input settings for the run here.
database = 'Reflectin Database Reordered.csv'
name = 'Reflectin_ZisDSQYNFH_Reordered'
targetZResidues = ['D', 'S', 'Q', 'Y', 'N', 'F', 'H']
alignments = 'reflectin_alignment_coords.csv'

FILEPATH = 'desiredWorkingDirectory'

inColor = 'darkblue'
outColor = 'lightblue'

countZAAs = False
visualizeDomainCoverage = True
genSimScores = False
visualizeSimMatrix = False

# Specify the directory name
directoryName = name + "_Data"

# Create the directory
try:
    os.mkdir(directoryName)
    print(f"Directory '{directoryName}' created successfully.")
except FileExistsError:
    print(f"Directory '{directoryName}' already exists.")
except PermissionError:
    print(f"Permission denied: Unable to create '{directoryName}'.")
except Exception as e:
    print(f"An error occurred: {e}")

settingCode.main(
    database,
    name,
    targetZResidues,
    alignments,
    inColor,
    outColor,
    [countZAAs, visualizeDomainCoverage, genSimScores, visualizeSimMatrix],
    FILEPATH
    )
