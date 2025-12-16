# Handle necessary functional imports
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import math
from collections import Counter

# Some useful global settings
pd.options.mode.chained_assignment = None  # default='warn'
plt.style.use('_mpl-gallery')


def findMetIndices(sequence):
    """
    This function creates and returns a list of the indices of methionines
    for a given sequence
    """

    metInds = []
    zResList = list()
    checkZRes = False

    for i, char in enumerate(sequence):
        if checkZRes:
            zResList.append(char)
            checkZRes = False

        if char == 'M':
            metInds.append(i+1)
            checkZRes = True

            if i+1 == len(sequence):
                zResList.append('None')

    if metInds == []:
        metInds = [1]

    return metInds, zResList


def calcMetDistances(metInds, zResList, targetZResidues):
    """
    This function uses the indices of methionines to calculate the distance
    between methionines, and then decides whether that distance is valid
    """

    # Defines a dataframe metIndsDF out of the indices list
    metIndsDF = pd.DataFrame(metInds, columns=['Met Indices'])

    # Build list of booleans for valid Z residues establishing Met chains
    validZResList = list()
    for z in zResList:
        if z in targetZResidues:
            validZResList.append(True)
        else:
            validZResList.append(False)

    metIndsDF['Valid Z Res'] = validZResList
    metIndsDF = metIndsDF.loc[metIndsDF['Valid Z Res']]

    # Calculate distance to next Met for each Met
    metIndsDF['Raw Distance to next Met'] = (
        metIndsDF['Met Indices'].diff().shift(-1)
    )

    # First pass assignment of Met chain status
    conditions = [
        (2 < metIndsDF['Raw Distance to next Met']) &
        (metIndsDF['Raw Distance to next Met'] <= 7),
        (metIndsDF['Raw Distance to next Met'] <= 2),
        (metIndsDF['Raw Distance to next Met'] > 7)
    ]
    labels = ['Valid', 'Short', 'Long']

    metIndsDF['Raw Valid Distance?'] = np.select(conditions, labels, 'Final')

    # Annotate neighbor residues
    metIndsDF['Next'] = metIndsDF['Raw Valid Distance?'].shift(-1)
    metIndsDF['Before'] = metIndsDF['Raw Valid Distance?'].shift(1)

    # Refined assignment of Met chain status
    conditions = [
        (metIndsDF['Raw Valid Distance?'] == 'Long'),
        (metIndsDF['Raw Valid Distance?'] == 'Short') &
        (metIndsDF['Next'] == 'Valid'),
        (metIndsDF['Raw Valid Distance?'] == 'Valid') &
        (metIndsDF['Before'] == 'Short'),
        (metIndsDF['Raw Valid Distance?'] == 'Valid') &
        (metIndsDF['Before'] != 'Short'),
        (metIndsDF['Raw Valid Distance?'] == 'Final')
    ]
    labels = ['Long', 'Valid', 'Trailing', 'Valid', 'Final']

    metIndsDF['Valid Distance?'] = np.select(conditions, labels, 'Remove')

    # Logically filter the data to remove 'Trailing' residues
    refMetIndsDF = metIndsDF.loc[
        metIndsDF['Valid Distance?'] != ('Trailing' or 'Remove'),
        [
            'Met Indices',
            'Raw Distance to next Met',
            'Raw Valid Distance?',
            'Next',
            'Valid Distance?'
        ]
    ]

    return metIndsDF, refMetIndsDF


def determineDomains(refMetIndsDF):
    """
    This function uses the refMetIndsDF to determine whether a group of
    'Valid' Met patterns constitutes a domain
    """

    # Convert 'Valid Distance?' to a list for iteration
    vldDists = refMetIndsDF['Valid Distance?'].tolist()
    vldChain = []
    chain = 0
    prev = 'First'  # Tracks previous state for chain continuity logic

    # Count continuous chains of 'Valid' distances
    for i in vldDists:
        if prev == 'First':
            chain = 0
        elif i == 'Long' and prev == 'Long':
            chain = 0
        elif i == 'Valid':
            chain = chain + 1
        elif i != 'Valid' and prev == 'Valid':
            chain = chain + 1
        else:
            chain = 0

        vldChain.append(chain)

        if i != 'Valid' and prev == 'Valid':
            chain = 0

        prev = i

    # Domain assignment logic
    inDomain = False
    domainChain = []
    endChain = True

    # Iterate backwards through vldChain and sorts patterns
    for i in reversed(vldChain):
        if i >= 3 and endChain is True:
            endChain = False
            inDomain = 'End'
        elif i >= 2 and endChain is False:
            inDomain = 'In'
        elif i == 2 and endChain is True:
            inDomain = 'Out'
        elif i == 1:
            endChain = True
        elif i == 0:
            inDomain = 'Out'

        domainChain.append(inDomain)

    # CRITICAL--reverses domainChain list--loop must iterate backwards
    domainChain.reverse()

    # Add results to refMetIndsDF dataframe
    refMetIndsDF['Valid Chain'] = vldChain
    refMetIndsDF['In Reflectin Domain?'] = domainChain

    return refMetIndsDF


def seqAssign(testSeq, refMetIndsDF, seqNum):
    """
    This function pulls out the domain assignments from the Met chain level
    and applies them to the AA sequence
    """

    # Convert sequence to DataFrame with one amino acid per row
    seqList = {'AA Res': list(testSeq)}
    seqDF = pd.DataFrame(seqList)

    # Add amino acid indices (1-indexed)
    seqNums = list(range(1, len(seqDF)+1))

    # Initialize storage and counters
    resInDomain = []
    rowIter = 0
    maxRow = len(refMetIndsDF)-1
    endCounter = 7  # Tracks trailing residues in "End" Met chains

    # Iterate through amino acid positions
    for i in seqNums:
        currentRow = list(refMetIndsDF.iloc[rowIter])

        if rowIter != maxRow:
            nextRow = list(refMetIndsDF.iloc[rowIter+1])

        status = currentRow[6]

        if status == 'End' and endCounter > 0:
            resInDomain.append('In')
            endCounter = endCounter - 1

        elif rowIter == maxRow:
            if status == 'End':
                resInDomain.append('Out')
            else:
                resInDomain.append(status)

        elif i < (nextRow[0]-1):
            if status == 'End':
                resInDomain.append('Out')
            else:
                resInDomain.append(status)

        else:
            if status == 'End':
                resInDomain.append('Out')
            else:
                resInDomain.append(status)

            endCounter = 7
            rowIter = rowIter + 1

    seqDF['AA Ind ' + str(seqNum)] = seqNums
    seqDF['Res in Domain ' + str(seqNum)] = resInDomain

    return seqDF  # Returns seqDF dataframe


def dummySeqAssign(testSeq, seqNum):
    """
    This functions converts a test sequence into a dataframe with amino acid
    indices and assigns all residues as 'Out' for the given sequence number
    """

    # Convert the given sequence to a list with one amino acid per term
    seqList = {'AA Res': list(testSeq)}
    seqDF = pd.DataFrame(seqList)

    # Create a list of amino acid indices based on the length of the sequence
    seqNums = list(range(1, len(seqDF)+1))

    # Add index and domain assignment columns
    seqDF['AA Ind ' + str(seqNum)] = seqNums
    seqDF['Res in Domain ' + str(seqNum)] = ['Out'] * len(seqDF)

    return seqDF


def visualizer(
        forInVisualizer,
        forOutVisualizer,
        allSeqDF,
        name,
        inColor,
        outColor,
        FILEPATH
 ):
    """
    This function creates a figure for the visual comparison of all reflectin
    domains across sequences
    """

    # Basic parameters for visualization
    seqCount = len(forInVisualizer)
    inColorList = [inColor] * seqCount
    outColorList = [outColor] * seqCount

    maxSeqLength = len(allSeqDF)
    xticksMax = math.ceil(maxSeqLength/100)*100

    # Y-axis labels and spacers
    yLabels = np.arange(1, seqCount+1, step=1).tolist()
    spacers = np.arange(2, (seqCount + 1)*2, step=2).tolist()

    # Define residues to display as 'In' and 'Out' of reflectin domains
    toDisplayIn = forInVisualizer['In Indices'].tolist()
    toDisplayOut = forOutVisualizer['Out Indices'].tolist()

    # Figure initialization
    width, height = 12, 20
    plt.figure(dpi=300)
    fig, ax = plt.subplots(figsize=(width, height))

    # Input data into the subplot as eventplot types
    ax.eventplot(
        toDisplayIn,
        orientation='horizontal',
        lineoffsets=spacers,
        linewidth=1.25,
        colors=inColorList
    )
    ax.eventplot(
        toDisplayOut,
        orientation='horizontal',
        lineoffsets=spacers,
        linewidth=1.25,
        colors=outColorList
    )

    # Format x- and y-axes
    ax.set(
        xlim=(0, maxSeqLength),
        xticks=(np.arange(0, xticksMax, step=100)),
        xlabel='Amino Acid Index'
    )
    ax.set(
        ylim=(0, (seqCount+1)*2),
        yticks=(spacers),
        ylabel='Sequence Index #'
    )

    ax.set_yticklabels(yLabels)

    ax.grid(
        True,
        linewidth=0.6,
        alpha=0.20,
        color='gray',
        linestyle='-'
    )

    # Invert y-axis so the sequences read from #1 to #seqCount
    plt.gca().invert_yaxis()

    # Save file
    plt.savefig(
        FILEPATH + name + '_Data/' + name + '.png',
        bbox_inches='tight'
    )


def bestFit(forInVisualizer, alignmentsDF, fullDatabase):
    """
    This function computes pairwise alignment scores for sequences in
    fullDatabase against the reference forInVisualizer
    """

    # Set up lists of iterable integers for comparison of sequences
    seqCount = len(fullDatabase)
    targetNums = list(range(1, seqCount + 1))
    queryNums = list(range(1, seqCount + 1))

    scoreDF = pd.DataFrame()

    # Compares parity of aligned sequences at the sequence level
    for targetNum in targetNums:
        scoreList = list()
        for queryNum in queryNums:
            queryAlign = alignmentsDF.iloc[queryNum-1].iloc[targetNum-1]
            alignList = cleanUpQueryAlign(queryAlign)

            targetInds = list()
            queryInds = list()

            readInd = 0
            while readInd + 1 < len(alignList[0]):
                targetInds.append(
                    list(
                        range(
                            alignList[0][readInd]+1,
                            alignList[0][readInd+1]+1
                        )
                    )
                )
                queryInds.append(
                    list(
                        range(
                            alignList[1][readInd]+1,
                            alignList[1][readInd+1]+1
                        )
                    )
                )
                readInd = readInd + 1

            resScoreList = list()

            for i, tarSeg in enumerate(targetInds):
                queSeg = queryInds[i]
                if tarSeg != []:
                    if queSeg == []:
                        for res in tarSeg:
                            resScoreList.append(0)
                    else:
                        for j, res in enumerate(tarSeg):
                            targetRow = forInVisualizer.iloc[targetNum-1]
                            targetIn = res in targetRow.loc['In Indices']

                            queryRow = forInVisualizer.iloc[queryNum-1]
                            queryIn = res in queryRow.loc['In Indices']

                            if targetIn and queryIn:
                                resScoreList.append(1)
                            elif not targetIn and not queryIn:
                                resScoreList.append(1)
                            else:
                                resScoreList.append(-1)

            rawScore = sum(resScoreList)
            score = rawScore/(len(resScoreList))
            scoreList.append(score)

        scoreColumn = pd.DataFrame(scoreList)
        scoreColumn.columns = ['Sequence #' + str(targetNum)]
        print("Finished Target Number: " + str(targetNum))
        scoreDF = pd.concat([scoreDF, scoreColumn], axis=1)

    return scoreDF


def cleanUpQueryAlign(queryAlign):
    """
    This function is a stopgap that cleans up some very annoying text
    formatting which results from the sequence alignment process
    """

    queryAlign = queryAlign.replace('\n', '')
    queryAlign = queryAlign.replace('    ', ',')
    queryAlign = queryAlign.replace('   ', ',')
    queryAlign = queryAlign.replace('  ', ',')
    queryAlign = queryAlign.replace(' ', ',')
    queryAlign = queryAlign.replace('[[,', '')
    queryAlign = queryAlign.replace(']]', '')
    alignList = queryAlign.split('],[,')
    alignList[0] = alignList[0].split(',')
    alignList[1] = alignList[1].split(',')
    alignList[0] = list(map(int, alignList[0]))
    alignList[1] = list(map(int, alignList[1]))

    return alignList


def scoreVisualizer(scoreDF, name, FILEPATH):
    """
    This function plots a heatmap of alignment scores from scoreDF
    """

    # Define ticks for heatmap
    ticks = list(range(1, len(scoreDF) + 1))
    ticks = list(map(str, ticks))
    scoreDF.columns = ticks
    scoreDF.index = ticks

    # Initialize figure and subplot
    width, height = 20, 20
    plt.figure(dpi=300)
    fig, ax = plt.subplots(figsize=(width, height))

    # Tweak visual parameters
    plt.imshow(scoreDF, cmap='Spectral', vmax=1)
    plt.colorbar(
        pad=0.015,
        aspect=40,
        shrink=0.82,
        label='Reflectin Domain Alignment Score'
    )
    plt.xticks(range(len(scoreDF)), scoreDF.columns, rotation=90)
    plt.yticks(range(len(scoreDF)), scoreDF.index)
    plt.xlabel('Protein Sequence #')
    plt.ylabel('Protein Sequence #')
    plt.grid(False)

    # Save figure
    plt.savefig(
        FILEPATH + name + '_Data/' + name + '_Scores.png',
        bbox_inches='tight'
    )


def main(
        database,
        name,
        targetZResidues,
        alignments,
        inColor,
        outColor,
        settings,
        FILEPATH
):
    """
    This main function receives run parameters from the input code and
    executes all necessary functionality based on the request
    """

    # Pull in databases and initalize necessary dataframes
    fullDatabase = pd.read_csv(database, encoding='unicode_escape')
    allSeqDF = pd.DataFrame()
    forInVisualizer = pd.DataFrame(columns=['Index #', 'In Indices'])
    forOutVisualizer = pd.DataFrame(columns=['Index #', 'Out Indices'])
    alignmentsDF = pd.read_csv(alignments, encoding='unicode_escape')

    # Initialize storage and iterators
    seqNum = 0
    totZResList = list()

    for row in fullDatabase.iterrows():
        # User feedback: Report current sequence
        seqNum = seqNum + 1
        print(seqNum)
        invalidLength = False

        # Define current test sequence
        testSeq = (row[1].iloc[4])

        # Call findMetIndices and pass the test sequence
        metInds, zResList = findMetIndices(testSeq)

        # Update totZResList for later analysis
        totZResList = (totZResList + zResList)

        # Call calcMetDistances with metInds list
        metIndsDF, refMetIndsDF = calcMetDistances(
            metInds,
            zResList,
            targetZResidues
        )

        # Handle case where there are no valid reflectin domains
        if len(refMetIndsDF) == 0:
            invalidLength = True

        # Call determine domains and pass refMetIndsDF
        refMetIndsDF = determineDomains(refMetIndsDF)

        # If there are valid domains
        if not invalidLength:
            # Call seqAssign
            preppedSeq = seqAssign(testSeq, refMetIndsDF, seqNum)
            # Filter preppedSeq for residues in reflectin domains
            inIndicesDF = preppedSeq.loc[
                preppedSeq['Res in Domain ' + str(seqNum)] == 'In'
            ]
            inIndicesList = inIndicesDF['AA Ind ' + str(seqNum)].tolist()
            # Filter preppedSeq for residues out of reflectin domains
            outIndicesDF = preppedSeq.loc[
                preppedSeq['Res in Domain ' + str(seqNum)] == 'Out'
            ]
            outIndicesList = outIndicesDF['AA Ind ' + str(seqNum)].tolist()
        # If there are no valid domains
        else:
            # Call dummySeqAssign: all residues are out of reflectin domains
            preppedSeq = dummySeqAssign(testSeq, seqNum)
            inIndicesList = list()
            outIndicesList = list(range(1, len(testSeq)+2, 1))

        # Concatenate the inIndicesList to the forInVisualizer dataframe
        forInVisualizer = pd.concat(
            [
                forInVisualizer,
                pd.DataFrame(
                    [[row[1].iloc[0], inIndicesList]],
                    columns=forInVisualizer.columns
                )
            ],
            ignore_index=True
        )

        # Concatenate the outIndicesList to the forOutVisualizer dataframe
        forOutVisualizer = pd.concat(
            [
                forOutVisualizer,
                pd.DataFrame(
                    [[row[1].iloc[0], outIndicesList]],
                    columns=forOutVisualizer.columns
                )
            ],
            ignore_index=True
        )

        # Concatenates columns containing preppedSeq for the given row
        allSeqDF = pd.concat([allSeqDF, preppedSeq], axis=1)

    # Outputs the allSeqDF dataframe to csv filetype
    allSeqDF.to_csv(FILEPATH + name + '_Data/' + name + '.csv')

    # If Z amino acid count is requested, perform it
    if settings[0]:
        zCounts = Counter(totZResList)
        print(zCounts)

    # If domain coverage visualization is requested, perform it
    if settings[1]:
        visualizer(
            forInVisualizer,
            forOutVisualizer,
            allSeqDF,
            name,
            inColor,
            outColor
        )

    # If similarity score generation is requested, perform it
    if settings[2]:
        scoreDF = bestFit(forInVisualizer, alignmentsDF, fullDatabase)
        scoreDF.to_csv(
            FILEPATH + name + '_Data/' + name + '_scores.csv',
            index=False
        )

    # If similarity matrix visualization is requested, perform it
    if settings[3]:
        scoreDF = pd.read_csv(
            FILEPATH + name + '_Data/' + name + '_scores.csv',
            encoding='unicode_escape'
        )
        scoreVisualizer(scoreDF, name)
