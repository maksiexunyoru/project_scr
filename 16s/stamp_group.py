__author__ = 'Donovan Parks'
__copyright__ = 'Copyright 2013'
__credits__ = ['Donovan Parks']
__license__ = 'GPL3'
__version__ = '2.1.3'
__date__ = 'June 26, 2015'
__maintainer__ = 'Donovan Parks'
__email__ = 'donovan.parks@gmail.com'
__status__ = 'Development'



import os
import sys
import platform
import string
import stamp.Dependencies
from PyQt4 import QtGui, QtCore
from stamp.metagenomics.stats.SampleStatsTests import SampleStatsTests
from stamp.metagenomics.stats.GroupStatsTests import GroupStatsTests
from stamp.metagenomics.stats.MultiGroupStatsTests import MultiGroupStatsTests
from stamp.metagenomics.fileIO.StampIO import StampIO
from stamp.metagenomics.fileIO.MetadataIO import MetadataIO
from stamp.metagenomics.GenericTable import GenericTable
from stamp.metagenomics.ProfileTree import ProfileTree
from stamp.metagenomics.SampleProfile import SampleProfile
from stamp.metagenomics.GroupProfile import GroupProfile
from stamp.metagenomics.MultiGroupProfile import MultiGroupProfile

from stamp.metagenomics.DirectoryHelper import getMainDir

from stamp.plugins.PlotsManager import PlotsManager
from stamp.plugins.PluginManager import PluginManager

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from mpl_toolkits.axes_grid import make_axes_locatable, Size
from numpy import seterr
from stamp.plugins.groups.AbstractGroupPlotPlugin import AbstractGroupPlotPlugin, TestWindow, ConfigureDialog
from stamp.plugins.groups.plots.configGUI.extendedErrorBarUI import Ui_ExtendedErrorBarDialog
from stamp.metagenomics import TableHelper
import os.path
import shlex
import glob
import argparse
import subprocess
import re
import math
import logging
import numpy as np









def get_args():
    """Gets arguments from command line inputs"""
    parser = argparse.ArgumentParser(description = 'STAMP analysis', add_help = True)
    parser.add_argument('-i', '--profileFile', action = "store", dest = "profileFile", help = 'Load metagenomic profiles  STAMP reads text files in tab-separated values (TSV) format', required = True, type=str)
    parser.add_argument('-m', '--metadataFile', action = "store", dest = "metadataFile", help = 'meta group file,a metadata file is a tab-separated values (TSV) file', required = True, type=str)
    parser.add_argument('-a', '--groupName1', action = "store", dest = "groupName1", help = 'group name 1', required = True, type=str)
    parser.add_argument('-b', '--groupName2', action = "store", dest = "groupName2", help = 'group name 2', required = True, type=str)
    parser.add_argument('-c', '--groupSamples1', action = "store", dest = "groupSamples1", help = 'group name samples 1', required = True,nargs = '+')
    parser.add_argument('-d', '--groupSamples2', action = "store", dest = "groupSamples2", help = 'group name samples 2', required = True,nargs = '+')
    parser.add_argument('-l', '--label', action = "store", dest = "label", help = 'label tax', required = True, type=str)
    parser.add_argument('-g', '--group', action = "store", dest = "group", help = 'group label to compare ', required = True, type=str)
    parser.add_argument('-w', '--width', action = "store", dest = "width", help = 'image width ', required = False, type=int,default=10)
    parser.add_argument('-q', '--coverage', action = "store", dest = "coverage", help = " confident '0.90', '0.95', '0.98', '0.99', '0.999'", required = False, type=float,default=0.95)

    parser.add_argument('-o', '--output', action = "store", dest = "outputDir", help = 'Location of the folder to place all resulting files. If folder does not exist, the program will create it.', required = False,default=os.getcwd(), type=str)
    parser.add_argument('-p', '--prefix', action = "store", dest = "prefix", help = 'prefix file  to save', required = True, type=str)
    #parser.add_argument('-pi', '--picrust', action = "store_true", dest = "picrust", help = 'Run analysis with PICRUSt biom file. Must use the cateogirze by function level 3. Next updates will reflect the difference levels.', default = False)
    return parser.parse_args()


args = get_args()


profileFile = os.path.abspath(args.profileFile)
metadataFile = os.path.abspath(args.metadataFile)
output_dir = os.path.abspath(args.outputDir)

settings = QtCore.QSettings("BeikoLab", "STAMP")
preferences = {}

preferences['Pseudocount'] = settings.value('Preferences/Pseudocount', 0.5).toDouble()[0]
preferences['Replicates'] = settings.value('Preferences/Replicates', 1000).toInt()[0]
preferences['Truncate feature names'] = settings.value('Preferences/Truncate feature names', True).toBool()
preferences['Length of truncated feature names'] = settings.value('Preferences/Length of truncated feature names', 50).toInt()[0]
preferences['Axes colour'] = QtGui.QColor(settings.value('Preferences/Axes colour', '#7f7f7f'))
preferences['All other samples colour'] = QtGui.QColor(settings.value('Preferences/All other samples colour', '#7f7f7f'))
preferences['Minimum reported p-value exponent'] = settings.value('Preferences/Minimum reported p-value exponent', -15).toDouble()[0]

preferences['Sample 1 colour'] = QtGui.QColor(128, 177, 211)
preferences['Sample 2 colour'] = QtGui.QColor(253, 180, 98)

preferences['Group colours'] = {}

preferences['Group colours'][args.groupName2]=QtGui.QColor(128, 177, 211)
preferences['Group colours'][args.groupName1]= QtGui.QColor(253, 180, 98)

preferences['Highlighted sample features'] = []
preferences['Highlighted group features'] = []
preferences['Highlighted multiple group features'] = []
preferences['Selected group feature'] = ''
preferences['Selected multiple group feature'] = ''
preferences['Axes colour'] = QtGui.QColor(settings.value('Preferences/Axes colour', '#7f7f7f'))
stampIO = StampIO(preferences)
metadataIO = MetadataIO(preferences)
pluginManager=PluginManager(preferences)
groupStatsTest = GroupStatsTests(preferences)
multCompDict = pluginManager.loadPlugins('stamp/plugins/common/multipleComparisonCorrections/')

        

profileTree, errMsg = stampIO.read(profileFile)

metadata, warningMsg = metadataIO.read(metadataFile, profileTree)
field=args.group


metadata.setActiveField(field, profileTree)

metadata.activeSamples=[]
metadata.activeSamples.extend(args.groupSamples1)
metadata.activeSamples.extend(args.groupSamples2)


groupName1 = args.groupName1
groupName2 = args.groupName2


parentHeading = 'Entire sample'
profileHeading = args.label




groupProfile = profileTree.createGroupProfile(groupName1, groupName2,parentHeading, profileHeading, metadata,
                                              'Retain unclassified reads') #Remove unclassified reads,Use only for calculating frequency profiles,Retain unclassified reads


 

groupStatTestDict = pluginManager.loadPlugins('stamp/plugins/groups/statisticalTests/')


test = groupStatTestDict["Welch's t-test"]  #["White's non-parametric t-test", "Welch's t-test", 't-test (equal variance)']
testType = 'Two-sided' # Two-sided
confIntervMethod = "Welch's inverted"  #[DP: bootstrap,DP: Welch's inverted,DP: t-test inverted]
coverage = float(args.coverage)  #['0.90', '0.95', '0.98', '0.99', '0.999']
groupStatsTest.run(test, testType, confIntervMethod, coverage, groupProfile, None)


multCompClass = multCompDict['No correction'] #'Benjamini-Hochberg FDR','Bonferroni' ,'No correction','Sidak','Storey FDR'
groupStatsTest.results.performMultCompCorrection(multCompClass)






groupStatsTest.results.selectAllFeautres()

signLevelFilter = 1-args.coverage


seqFilter = None
group1Filter = None
group2Filter = None



parentSeqFilter = None
parentGroup1Filter = None
parentGroup2Filter = None

# effect size filters

effectSizeMeasure1 = None
minEffectSize1 = None


effectSizeMeasure2 = None
minEffectSize2 = None


effectSizeOperator = 'OR'  #'AND'



groupStatsTest.results.filterFeatures(signLevelFilter, seqFilter, group1Filter, group2Filter,
                                                                                    parentSeqFilter, parentGroup1Filter, parentGroup2Filter,
                                                                                    effectSizeMeasure1, minEffectSize1, effectSizeOperator,
                                                                                    effectSizeMeasure2, minEffectSize2)



class ExtendedErrorBarPlot(AbstractGroupPlotPlugin):
    '''
    Extended error bar plot.
    '''     
    def __init__(self, preferences, parent=None):
        AbstractGroupPlotPlugin.__init__(self, preferences, parent)
        
        self.name = 'Extended error bar'
        self.type = 'Statistical'
        self.sortingField= 'p-values'
        self.bShowCorrectedPvalues=True
        self.legendPos=2
        self.figHeightPerRow=0.2
        self.figWidth=10
        self.bShowBarPlot=True
        self.bShowPValueLabels=True
        self.bCustomLimits=False
        self.minX=-0.03
        self.maxX=0.07
        self.bSupportsHighlight = True
        self.bPlotFeaturesIndividually = False
        self.markerSize =30
        self.endCapSize=2
        self.bShowStdDev=False

    def mirrorProperties(self, plotToCopy):
        self.name = plotToCopy.name
        
        self.figWidth = plotToCopy.figWidth
        self.figHeightPerRow = plotToCopy.figHeightPerRow
        
        self.sortingField = plotToCopy.sortingField
        
        self.bShowBarPlot = plotToCopy.bShowBarPlot
        self.bShowPValueLabels = plotToCopy.bShowPValueLabels
        
        self.bShowCorrectedPvalues = plotToCopy.bShowCorrectedPvalues
        
        self.bCustomLimits = plotToCopy.bCustomLimits
        self.minX = plotToCopy.minX
        self.maxX = plotToCopy.maxX
        
        self.markerSize = plotToCopy.markerSize
        self.bShowStdDev = plotToCopy.bShowStdDev
        self.endCapSize = plotToCopy.endCapSize
        
        self.legendPos = plotToCopy.legendPos
    
    def plot(self, profile, statsResults,out=None):
        # *** Check if there is sufficient data to generate the plot
        if len(statsResults.activeData) <= 0:
            self.emptyAxis()            
            return
        
        features = statsResults.getColumn('Features')


        
        # *** Colour of plot elements
        axesColour = str(self.preferences['Axes colour'].name())
        group1Colour = str(self.preferences['Group colours'][profile.groupName1].name())
        group2Colour = str(self.preferences['Group colours'][profile.groupName2].name())
                        
        # *** Colour of plot elements
        highlightColor = (0.9, 0.9, 0.9)
        
        # *** Sort data
        if self.sortingField == 'p-values':
            statsResults.activeData = TableHelper.SortTable(statsResults.activeData,\
                                                                                                                [statsResults.dataHeadings['pValues']], False)
        elif self.sortingField == 'Effect sizes':
            statsResults.activeData = TableHelper.SortTable(statsResults.activeData,\
                                                                                                                [statsResults.dataHeadings['EffectSize']], 
                                                                                                                True, True, False)
            
        elif self.sortingField == 'Feature labels':
            statsResults.activeData = TableHelper.SortTableStrCol(statsResults.activeData,\
                                                                                                                statsResults.dataHeadings['Features'], False)

        features = statsResults.getColumn('Features')    # get sorted feature labels
                    
        # *** Create lists for each quantity of interest
        if statsResults.multCompCorrection.method == 'False discovery rate':
            pValueTitle = 'q-value'
        else:
            pValueTitle = 'p-value'

        if self.bShowCorrectedPvalues:
            pValueLabels = statsResults.getColumnAsStr('pValuesCorrected')
            if statsResults.multCompCorrection.method != 'No correction':
                pValueTitle += ' (corrected)'
        else:
            pValueLabels = statsResults.getColumnAsStr('pValues')
            
        effectSizes = statsResults.getColumn('EffectSize')
        
        lowerCIs = statsResults.getColumn('LowerCI')
        upperCIs = statsResults.getColumn('UpperCI')
        ciTitle = ('%.3g' % (statsResults.oneMinusAlpha()*100)) + '% confidence intervals'
            
        # *** Truncate feature labels
        highlightedFeatures = list(self.preferences['Highlighted group features'])
        if self.preferences['Truncate feature names']:
            length = self.preferences['Length of truncated feature names']
            
            for i in xrange(0, len(features)):
                if len(features[i]) > length+3:
                    features[i] = features[i][0:length] + '...'
                                
            for i in xrange(0, len(highlightedFeatures)):
                if len(highlightedFeatures[i]) > length+3:
                    highlightedFeatures[i] = highlightedFeatures[i][0:length] + '...'
                    
        # *** Check that there is at least one significant feature
        if len(features) <= 0:
            self.emptyAxis('No significant features')
            print('No significant features\n')
            return
                
        #ValueError: Image size of 3600x102315 pixels is too large. It must be less than 2^16 in each direction.
        if len(features)>1000:
            self.emptyAxis('too many significant features (>1000) to draw a picture')
            print("too many significant features (>%s) to draw a picture\n"%str(len(features)))
            return
            
                
        # *** Adjust effect size for axis scale
        dominateInSample2 = []
        percentage1 = []
        percentage2 = []
        for i in xrange(0, len(effectSizes)):
            if statsResults.bConfIntervRatio:
                if effectSizes[i] < 1:
                    # mirror CI across y-axis
                    effectSizes[i] = 1.0 / effectSizes[i]
                    lowerCI = effectSizes[i] - (1.0 / upperCIs[i])
                    upperCI = (1.0 / lowerCIs[i]) - effectSizes[i]

                    lowerCIs[i] = lowerCI
                    upperCIs[i] = upperCI

                    dominateInSample2.append(i)
                else:
                    lowerCIs[i] = effectSizes[i] - lowerCIs[i]
                    upperCIs[i] = upperCIs[i] - effectSizes[i] 
            else:
                lowerCIs[i] = effectSizes[i] - lowerCIs[i]
                upperCIs[i] = upperCIs[i] - effectSizes[i]
                if effectSizes[i] < 0.0:
                    dominateInSample2.append(i)

        # *** Set figure size
        if self.legendPos == 3 or self.legendPos == 4 or self.legendPos == 8: # bottom legend
            heightBottomLabels = 0.56    # inches
        else:
            heightBottomLabels = 0.4    # inches
            
        heightTopLabels = 0.25
        

        plotHeight = self.figHeightPerRow*len(features) 
        
        
        
        self.imageWidth = self.figWidth
        self.imageHeight = plotHeight + heightBottomLabels + heightTopLabels
        
        self.fig.set_size_inches(self.imageWidth, self.imageHeight)    
                
        # *** Determine width of y-axis labels
        yLabelBounds = self.yLabelExtents(features, 8)
        
        # *** Size plots which comprise the extended errorbar plot
        self.fig.clear()

        spacingBetweenPlots = 0.25    # inches
        widthNumSeqPlot = 1.25    # inches
        if self.bShowBarPlot == False:
            widthNumSeqPlot = 0.0
            spacingBetweenPlots = 0.0
        
        widthPvalueLabels = 0.6    # inches
        if self.bShowPValueLabels == False:
            widthPvalueLabels = 0.1
                 
        yPlotOffsetFigSpace = heightBottomLabels / self.imageHeight
        heightPlotFigSpace = plotHeight / self.imageHeight
             
        xPlotOffsetFigSpace = yLabelBounds.width + 0.1 / self.imageWidth
        pValueLabelWidthFigSpace =    widthPvalueLabels / self.imageWidth
        widthPlotFigSpace = 1.0 - pValueLabelWidthFigSpace - xPlotOffsetFigSpace
        
        widthErrorBarPlot = widthPlotFigSpace*self.imageWidth - widthNumSeqPlot - spacingBetweenPlots
                
        axInitAxis = self.fig.add_axes([xPlotOffsetFigSpace,yPlotOffsetFigSpace,widthPlotFigSpace,heightPlotFigSpace])        
        divider = make_axes_locatable(axInitAxis)    
        divider.get_vertical()[0] = Size.Fixed(len(features)*self.figHeightPerRow)
     
        if self.bShowBarPlot == True:     
            divider.get_horizontal()[0] = Size.Fixed(widthNumSeqPlot)
            axErrorbar = divider.new_horizontal(widthErrorBarPlot, pad=spacingBetweenPlots, sharey=axInitAxis)
            self.fig.add_axes(axErrorbar)
        else:
            divider.get_horizontal()[0] = Size.Fixed(widthErrorBarPlot)
            axErrorbar = axInitAxis
                
        # *** Plot of sequences for each subsystem
        if self.bShowBarPlot == True:
            axNumSeq = axInitAxis

            meanRelFreqSeqs1 = statsResults.getColumn('MeanRelFreq1')
            meanRelFreqSeqs2 = statsResults.getColumn('MeanRelFreq2')
            
            if self.bShowStdDev:
                stdDev1 = statsResults.getColumn('StdDevRelFreq1')
                stdDev2 = statsResults.getColumn('StdDevRelFreq2')
                endCapSize = self.endCapSize
            else:
                stdDev1 = [0] * len(meanRelFreqSeqs1)
                stdDev2 = [0] * len(meanRelFreqSeqs2)
                endCapSize = 0

            axNumSeq.barh(np.arange(len(features))+0.0, meanRelFreqSeqs1, height = 0.3, xerr=stdDev1, color=group1Colour, ecolor='black', capsize=endCapSize)
            axNumSeq.barh(np.arange(len(features))-0.3, meanRelFreqSeqs2, height = 0.3, xerr=stdDev2, color=group2Colour, ecolor='black', capsize=endCapSize)
            for value in np.arange(-0.5, len(features)-1, 2):
                axNumSeq.axhspan(value, value+1, facecolor=highlightColor,edgecolor='none',zorder=-1)
            
            axNumSeq.set_xlabel('Mean proportion (%)')
            maxPercentage = max(max(meanRelFreqSeqs1), max(meanRelFreqSeqs2))
            axNumSeq.set_xticks([0, maxPercentage])
            axNumSeq.set_xlim([0, maxPercentage*1.05])
            maxPercentageStr = '%.1f' % maxPercentage
            axNumSeq.set_xticklabels(['0.0', maxPercentageStr])
                
            axNumSeq.set_yticks(np.arange(len(features)))
            axNumSeq.set_yticklabels(features)
            axNumSeq.set_ylim([-1, len(features)])
            
            for label in axNumSeq.get_yticklabels():
                if label.get_text() in highlightedFeatures:
                    label.set_color('red')
                    
            for a in axNumSeq.yaxis.majorTicks:
                a.tick1On=False
                a.tick2On=False
                    
            for a in axNumSeq.xaxis.majorTicks:
                a.tick1On=True
                a.tick2On=False
                
            for line in axNumSeq.yaxis.get_ticklines(): 
                line.set_color(axesColour)
                
            for line in axNumSeq.xaxis.get_ticklines(): 
                line.set_color(axesColour)
                    
            for loc, spine in axNumSeq.spines.iteritems():
                if loc in ['left', 'right','top']:
                    spine.set_color('none') 
                else:
                    spine.set_color(axesColour)
                        
        # *** Plot confidence intervals for each subsystem
        lastAxes = axErrorbar
        markerSize = math.sqrt(float(self.markerSize))
        axErrorbar.errorbar(effectSizes, np.arange(len(features)), xerr=[lowerCIs,upperCIs], fmt='o', ms=markerSize, mfc=group1Colour, mec='black', ecolor='black', zorder=10)
        effectSizesSample2 = [effectSizes[value] for value in dominateInSample2]
        axErrorbar.plot(effectSizesSample2, dominateInSample2, ls='', marker='o', ms=markerSize, mfc=group2Colour, mec='black', zorder=100)
        
        if statsResults.bConfIntervRatio:
            axErrorbar.vlines(1, -1, len(features), linestyle='dashed', color=axesColour)
        else:
            axErrorbar.vlines(0, -1, len(features), linestyle='dashed', color=axesColour)
        
        for value in np.arange(-0.5, len(features)-1, 2):
            axErrorbar.axhspan(value, value+1, facecolor=highlightColor,edgecolor='none',zorder=1)

        axErrorbar.set_title(ciTitle) 
        axErrorbar.set_xlabel('Difference in mean proportions (%)')
        
        if self.bCustomLimits:
            axErrorbar.set_xlim([self.minX, self.maxX])
        else:
            self.minX, self.maxX = axErrorbar.get_xlim()
 
        if self.bShowBarPlot == False:
            axErrorbar.set_yticks(np.arange(len(features)))
            axErrorbar.set_yticklabels(features)
            axErrorbar.set_ylim([-1, len(features)])
            
            for label in axErrorbar.get_yticklabels():
                if label.get_text() in self.preferences['Highlighted group features']:
                    label.set_color('red')
        else:
            for label in axErrorbar.get_yticklabels():
                label.set_visible(False)
                
            for a in axErrorbar.yaxis.majorTicks:
                a.set_visible(False)
                
        for a in axErrorbar.xaxis.majorTicks:
            a.tick1On=True
            a.tick2On=False
                
        for a in axErrorbar.yaxis.majorTicks:
            a.tick1On=False
            a.tick2On=False
            
        for line in axErrorbar.yaxis.get_ticklines(): 
            line.set_visible(False)
                
        for line in axErrorbar.xaxis.get_ticklines(): 
            line.set_color(axesColour)

        for loc, spine in axErrorbar.spines.iteritems():
            if loc in ['left','right','top']:
                spine.set_color('none') 
            else:
                spine.set_color(axesColour)
                        
        # *** Show p-values on right of last plot
        if self.bShowPValueLabels == True:
            axRight = lastAxes.twinx()
            axRight.set_yticks(np.arange(len(pValueLabels)))
            axRight.set_yticklabels(pValueLabels)
            axRight.set_ylim([-1, len(pValueLabels)])
            axRight.set_ylabel(pValueTitle)
            
            for a in axRight.yaxis.majorTicks:
                a.tick1On=False
                a.tick2On=False
                
            for loc, spine in axRight.spines.iteritems():
                spine.set_color('none') 
                
        # *** Legend
        if self.legendPos != -1:
            legend1 = Rectangle((0, 0), 1, 1, fc=group1Colour)
            legend2 = Rectangle((0, 0), 1, 1, fc=group2Colour)
            legend = self.fig.legend([legend1, legend2], (profile.groupName1, profile.groupName2), loc=self.legendPos, ncol=2)
            legend.get_frame().set_linewidth(0)
        if out:
            self.fig.subplots_adjust()
            self.fig.savefig(out+'.png',pad_inches=0.5,dpi=300,bbox_inches='tight')
            self.fig.savefig(out+'.pdf',bbox_inches='tight')
    def configure(self, profile, statsResults):
        self.statsResults = statsResults
        
        self.configDlg = ConfigureDialog(Ui_ExtendedErrorBarDialog)
        
        # set enabled state of controls
        self.configDlg.ui.chkShowStdDev.setChecked(self.bShowBarPlot)
        self.configDlg.ui.spinEndCapSize.setValue(self.bShowBarPlot)
        self.configDlg.ui.spinMinimumX.setEnabled(self.bCustomLimits)
        self.configDlg.ui.spinMaximumX.setEnabled(self.bCustomLimits)

        # set current value of controls
        self.configDlg.ui.cboSortingField.setCurrentIndex(self.configDlg.ui.cboSortingField.findText(self.sortingField))
        
        self.configDlg.ui.spinFigWidth.setValue(self.figWidth)
        self.configDlg.ui.spinFigRowHeight.setValue(self.figHeightPerRow)
        
        self.configDlg.ui.chkShowBarPlot.setChecked(self.bShowBarPlot)
        self.configDlg.ui.chkPValueLabels.setChecked(self.bShowPValueLabels)
        
        self.configDlg.ui.chkCorrectedPvalues.setChecked(self.bShowCorrectedPvalues)
        
        self.configDlg.ui.chkCustomLimits.setChecked(self.bCustomLimits)
        self.configDlg.ui.spinMinimumX.setValue(self.minX)
        self.configDlg.ui.spinMaximumX.setValue(self.maxX)
        
        self.configDlg.ui.spinMarkerSize.setValue(self.markerSize)
        
        self.configDlg.ui.chkShowStdDev.setChecked(self.bShowStdDev)
        self.configDlg.ui.spinEndCapSize.setValue(self.endCapSize)
        
        if self.legendPos == 2:
            self.configDlg.ui.radioLegendPosUpperLeft.setChecked(True)
        elif self.legendPos == 3:
            self.configDlg.ui.radioLegendPosLowerLeft.setChecked(True)
        elif self.legendPos == 4:
            self.configDlg.ui.radioLegendPosLowerRight.setChecked(True)
        elif self.legendPos == 8:
            self.configDlg.ui.radioLegendPosLowerCentre.setChecked(True)
        else:
            self.configDlg.ui.radioLegendPosNone.setChecked(True)
                
        if self.configDlg.exec_() == QtGui.QDialog.Accepted:
            QtGui.QApplication.instance().setOverrideCursor(QtGui.QCursor(QtCore.Qt.WaitCursor))
            
            self.sortingField = str(self.configDlg.ui.cboSortingField.currentText())
            
            self.figWidth = self.configDlg.ui.spinFigWidth.value()
            self.figHeightPerRow = self.configDlg.ui.spinFigRowHeight.value()
            
            self.bShowBarPlot = self.configDlg.ui.chkShowBarPlot.isChecked()
            self.bShowPValueLabels = self.configDlg.ui.chkPValueLabels.isChecked()            
            self.bShowCorrectedPvalues = self.configDlg.ui.chkCorrectedPvalues.isChecked()
            
            self.bCustomLimits = self.configDlg.ui.chkCustomLimits.isChecked()
            self.minX = self.configDlg.ui.spinMinimumX.value()
            self.maxX = self.configDlg.ui.spinMaximumX.value()
            
            self.markerSize = self.configDlg.ui.spinMarkerSize.value()
            
            self.bShowStdDev = self.configDlg.ui.chkShowStdDev.isChecked()
            self.endCapSize = self.configDlg.ui.spinEndCapSize.value()
            
            # legend position            
            if self.configDlg.ui.radioLegendPosUpperLeft.isChecked() == True:
                self.legendPos = 2
            elif self.configDlg.ui.radioLegendPosLowerLeft.isChecked() == True:
                self.legendPos = 3
            elif self.configDlg.ui.radioLegendPosLowerCentre.isChecked() == True:
                self.legendPos = 8
            elif self.configDlg.ui.radioLegendPosLowerRight.isChecked() == True:
                self.legendPos = 4
            else:
                self.legendPos = -1
            
            self.settings.setValue('group: ' + self.name + '/width', self.figWidth)
            self.settings.setValue('group: ' + self.name + '/row height', self.figHeightPerRow)
            self.settings.setValue('group: ' + self.name + '/field', self.sortingField)
            self.settings.setValue('group: ' + self.name + '/sequences subplot', self.bShowBarPlot)
            self.settings.setValue('group: ' + self.name + '/p-value labels', self.bShowPValueLabels)
            self.settings.setValue('group: ' + self.name + '/show corrected p-values', self.bShowCorrectedPvalues)
            self.settings.setValue('group: ' + self.name + '/use custom limits', self.bCustomLimits)
            self.settings.setValue('group: ' + self.name + '/minimum', self.minX)
            self.settings.setValue('group: ' + self.name + '/maximum', self.maxX)
            self.settings.setValue('group: ' + self.name + '/marker size', self.markerSize)
            self.settings.setValue('group: ' + self.name + '/show std. dev.', self.bShowStdDev)
            self.settings.setValue('group: ' + self.name + '/end cap size', self.endCapSize)
            self.settings.setValue('group: ' + self.name + '/legend position', self.legendPos)

            self.plot(profile, statsResults)
            
            QtGui.QApplication.instance().restoreOverrideCursor()     



        
myplot=ExtendedErrorBarPlot(preferences)
myplot.figWidth=args.width
myplot.plot(groupProfile,groupStatsTest.results,args.outputDir+'/'+args.prefix)
#myplot.savePlot(args.outputDir+'/'+args.prefix+'bb.pdf')
