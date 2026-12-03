# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors:     J.M. De la Rosa Trevin (jmdelarosa@cnb.csic.es)
# *              Pablo Conesa (pconesa@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import json
import os
from os.path import join, exists, abspath, basename
import numpy as np
import subprocess
import multiprocessing
from datetime import datetime
from PIL import Image as ImagePIL
from PIL import ImageDraw
from statistics import median, mean

from pyworkflow.protocol import getUpdatedProtocol
import pyworkflow.utils as pwutils

from pwem.emlib.image import ImageHandler

from .summary_provider import SummaryProvider

# --------------------- CONSTANTS -----------------------------------
# These constants are the keys used in the ctfMonitor function
# getData() to store paths to micrographs, psd files and shift plots
MIC_PATH = 'imgMicPath'
PSD_PATH = 'imgPsdPath'
SHIFT_PATH = 'imgShiftPath'
PICK_PATH = 'imgPickPath'
# These constants are the name of the folders where thumbnails
# for the html report will be stored. They are also the keys to
# used in the execution.summary.template.html to read data (where
# they will need to be changed if they're changed here)
MIC_THUMBS = 'imgMicThumbs'
PSD_THUMBS = 'imgPsdThumbs'
SHIFT_THUMBS = 'imgShiftThumbs'
PICK_THUMBS = 'imgPickThumbs'
MIC_ID = 'micId'
DEFOCUS_HIST_BIN_WIDTH = 0.5
RESOLUTION_HIST_BIN_WIDTH = 0.5
COORD = []


class ReportHtml:
    """
    Creates and maintains a continuously updated HTML-based monitoring and visualization environment for
    scientific processing workflows, providing real-time summaries, quality metrics, image thumbnails,
    and operational status information.

    AI Generated:

    Report Html (ReportHtml) — User Manual
        Overview

        The ReportHtml class provides a web-oriented reporting and visualization system designed for
        monitoring ongoing scientific processing workflows. Its main objective is to generate interactive
        HTML summaries that allow users to inspect workflow progress, review image quality indicators,
        monitor processing rates, and evaluate system activity in near real time.

        In cryo-EM and large-scale imaging environments, processing pipelines often execute continuously
        while generating large quantities of intermediate data and diagnostic measurements. This reporting
        system enables facility users, operators, and collaborators to follow workflow execution remotely
        through browser-accessible summaries without requiring direct access to the processing environment.

        General Workflow

        The reporting infrastructure gathers information from multiple workflow monitoring components,
        including acquisition summaries, CTF estimation monitors, movie gain analysis, alignment outputs,
        and computational resource statistics. These data are integrated into a unified HTML report that
        is periodically refreshed during processing.

        The generated report combines textual summaries, graphical statistics, historical measurements,
        image thumbnails, and execution status indicators. This allows users to monitor both biological
        data quality and computational workflow stability simultaneously.

        Workflow Summary and Acquisition Information

        The reporting system organizes workflow outputs into structured summaries where processing steps
        and generated datasets can be inspected hierarchically. This improves transparency in complex
        pipelines where multiple protocols contribute intermediate and final outputs.

        Acquisition metadata are also incorporated into the report so users can verify microscope settings,
        pixel sampling information, magnification parameters, and related experimental conditions. Such
        information is biologically important because acquisition quality strongly influences downstream
        reconstruction accuracy and interpretability.

        Thumbnail Generation and Image Visualization

        One of the central objectives of the reporting environment is providing visual inspection of
        acquired and processed micrographs. The system generates lightweight thumbnail representations of
        micrographs, power spectra, and motion correction plots suitable for rapid web visualization.

        These thumbnails allow users to assess image quality remotely without transferring full-resolution
        datasets. In cryo-EM workflows, early visual inspection is particularly important for identifying
        contamination, drift, charging effects, ice quality problems, or acquisition instability before
        extensive processing resources are consumed.

        The reporting system supports both incremental image generation during streaming acquisition and
        batch-oriented generation for larger completed datasets.

        CTF and Quality Monitoring

        The report integrates CTF-related statistics and visualization data to support continuous quality
        assessment throughout processing. Defocus distributions, resolution histograms, phase shift
        measurements, and time-series trends are incorporated into the monitoring environment.

        These biological quality indicators help users evaluate microscope stability, acquisition
        consistency, and reconstruction suitability over time. Monitoring trends dynamically is especially
        valuable in automated cryo-EM facilities where rapid detection of acquisition problems can prevent
        substantial data loss.

        Processing Rate and Workflow Progress

        The reporting system also estimates processing throughput and workflow activity rates. By tracking
        the evolution of generated outputs over time, users can identify acceleration, slowdown, or
        interruptions in data processing pipelines.

        Such operational monitoring is valuable in high-throughput facilities where workflow efficiency and
        computational stability directly influence microscope utilization and project turnaround times.

        System Resource Monitoring

        In addition to imaging-related metrics, the reporting environment integrates computational system
        statistics. Monitoring processor activity, memory usage, and related infrastructure indicators
        allows administrators and advanced users to evaluate processing load and identify computational
        bottlenecks.

        Combining biological quality measurements with infrastructure monitoring provides a comprehensive
        operational perspective over both scientific and computational aspects of the workflow.

        Dynamic Report Publication

        The reporting framework supports periodic publication and synchronization of generated reports to
        external locations. This capability enables remote dashboards, institutional portals, and shared
        monitoring environments where collaborators and facility staff can review workflow evolution in
        real time.

        Such remote accessibility is especially important in distributed research environments where data
        acquisition, processing, and interpretation may occur across different systems or institutions.

        Final Perspective

        The ReportHtml class serves as a comprehensive visualization and monitoring framework for
        scientific imaging workflows. By integrating acquisition metadata, processing summaries, image
        thumbnails, quality statistics, throughput estimation, and system monitoring into a continuously
        updated HTML environment, it enables efficient real-time supervision of cryo-EM and imaging
        pipelines while improving transparency, operational awareness, and collaborative accessibility.
    """
    def __init__(self, protocol, ctfMonitor, sysMonitor, movieGainMonitor, publishCmd=None, **kwargs):
        # The CTF protocol to monitor
        self.protocol = protocol
        self.ctfProtocol = protocol._getCtfProtocol()
        self.alignProtocol = protocol._getAlignProtocol()
        self.picking = protocol._getPickingProtocol()
        self.micThumbSymlinks = False
        self.reportPath = protocol.reportPath
        self.reportDir = protocol.reportDir
        self.provider = SummaryProvider(protocol)
        self.ctfMonitor = ctfMonitor
        self.sysMonitor = sysMonitor
        self.movieGainMonitor = movieGainMonitor
        self.lastThumbIndex = 0
        self.thumbsReady = 0
        self.itemsAddedMovies = []
        self.itemsAddedAlign = []
        self.itemsAddedCTF = []

        self.diffItemsAddedMovies = []
        self.diffItemsAddedAlign = []
        self.diffItemsAddedCTF = []

        self.thresholdRate = 0.1

        self.thumbPaths = {MIC_THUMBS: [],
                           PSD_THUMBS: [],
                           SHIFT_THUMBS: [],
                           PICK_THUMBS:[],
                           MIC_PATH: [],
                           SHIFT_PATH: [],
                           PSD_PATH: [],
                           PICK_PATH: [],
                           MIC_ID: [],
                           }
        self.coordSet = []
        # Get the html template to be used, by default use the one
        # in scipion/config/templates
        self.template = self._getHTMLTemplatePath()

        self.publishCmd = publishCmd
        self.refreshSecs = kwargs.get('refreshSecs', 60)
        self.one_minute_freq_operator = self.refreshSecs / 60.0
        self.five_minute_freq_operator = self.refreshSecs / 300.0

    def _getHTMLTemplatePath(self):
        """ Returns the path of the customized template at
        config/execution.summary.html or the standard scipion HTML template"""
        # Try if there is a customized template
        template = os.path.join(os.path.dirname(pwutils.Config.SCIPION_CONFIG),
                                'execution.summary.html')

        if not os.path.exists(template):
            print("Customized HTML template not found at %s." % template)
            template = os.path.join(self.protocol.getPlugin().getPluginTemplateDir(),
                                    'execution.summary.template.html')
            print("Using provided one at %s." % template)
        else:
            print("Customized HTML template found at %s." % template)
        return template

    def getHTMLReportText(self):
        if exists(self.template):
            return open(self.template, encoding="utf-8").read()
        else:
            return ""

    def info(self, msg):
        if self.protocol._log is not None:
            self.protocol.info(msg)
        else:
            print(msg)

    def checkNewThumbsReady(self):
        thumbKeys = [MIC_THUMBS]
        if PSD_THUMBS in self.thumbPaths.keys():
            lastThumb = min(len(self.thumbPaths[PSD_THUMBS]), len(self.thumbPaths[MIC_THUMBS]))
            thumbKeys.append(PSD_THUMBS)
        else:
            lastThumb = len(self.thumbPaths[MIC_THUMBS])
        if SHIFT_THUMBS in self.thumbPaths.keys():
            thumbKeys.append(SHIFT_THUMBS)
        for i in range(self.thumbsReady, lastThumb):
            pathsReady = [exists(join(self.reportDir, self.thumbPaths[k][i])) for k in thumbKeys]
            if all(pathsReady):
                self.thumbsReady += 1
            else:
                break
        return self.thumbsReady

    def setUp(self):
        """Setup actions for the html report: create directories to store
        thumbnails, check if thumbnails are already generated in the
        alignment protocol.
        """
        # make report folders
        pwutils.makePath(join(self.reportDir, MIC_THUMBS),
                         join(self.reportDir, PSD_THUMBS),
                         join(self.reportDir, SHIFT_THUMBS))
        # check if align protocol already has thumbnails
        if (hasattr(self.alignProtocol, 'doComputeMicThumbnail')
                and self.alignProtocol._doComputeMicThumbnail()):
            self.micThumbSymlinks = True

    def getCoordset(self):
        # TODO get this output names from Protocol constants
            if hasattr(self.picking, 'outputCoordinates'):
                return self.picking.outputCoordinates 
            elif hasattr(self.picking, 'outputCoordinates'):
                return self.picking.outputCoordinates
            else:
                return None
            
    def getboxsice(self):
        # TODO get this output names from Protocol constants
            if hasattr(self.picking, 'boxsize'):
                return self.picking.boxsize
            elif hasattr(self.picking, 'boxsize'):
                return self.picking.boxsize
            else:
                return None

    def getThumbPaths(self, thumbsDone=0, ctfData=None, ext='jpg', micIdSet=None):
        """Adds to self.thumbPaths the paths to the report thumbnails
           that come from the alignment and/or ctf protocol.

            ===== Params =====
            - thumbsDone: how many thumbnails have already been generated.
                          we will get paths starting from this index
            - ctfData: dict resulting from ctfMonitor.getData()
            - ext: extension of the thumbnail images. Defaults to png.
            - micIdSet: mic indexes to use
        """
        def getMicSet(alignedProt):
            # TODO get this output names from Protocol constants
            if hasattr(alignedProt, 'outputMicrographsDoseWeighted'):
                return alignedProt.outputMicrographsDoseWeighted
            elif hasattr(alignedProt, 'outputMicrographs'):
                return alignedProt.outputMicrographs
            else:
                return None

        # get psd thumbs from ctfData
        if ctfData is not None:
            for i in range(thumbsDone, len(ctfData[PSD_PATH])):
                psdPath = ctfData[PSD_PATH][i]
                movie = basename(os.path.dirname(psdPath))
                psdThumb = join(PSD_THUMBS, "%s_%s" % (movie, pwutils.replaceExt(basename(psdPath), ext)))
                self.thumbPaths[PSD_THUMBS].append(psdThumb)
                self.thumbPaths[PSD_PATH].append(psdPath)

        # get alignment and mic thumbs
        if self.alignProtocol is not None:
            getMicFromCTF = False
            updatedProt = getUpdatedProtocol(self.alignProtocol)
            outputSet = getMicSet(updatedProt)
            if outputSet is not None:
                if micIdSet is None:
                    micIdSet = list(outputSet.getIdSet())
            else:
                return

        elif self.ctfProtocol is not None:
            getMicFromCTF = True
            updatedProt = getUpdatedProtocol(self.ctfProtocol)
            if hasattr(updatedProt, 'outputCTF'):
                outputSet = updatedProt.outputCTF
                if micIdSet is None:
                    micIdSet = list(outputSet.getIdSet())
            else:
                return
        else:
            return
        
        if self.picking is not None:
            updatedProt = getUpdatedProtocol(self.picking)

        for micId in micIdSet[thumbsDone:]:
            mic = outputSet[micId]
            if getMicFromCTF:
                mic = mic.getMicrograph()
            if hasattr(mic, 'thumbnail'):
                srcMicFn = abspath(mic.thumbnail.getFileName())
            else:
                srcMicFn = abspath(mic.getFileName())
            micThumbFn = join(MIC_THUMBS, pwutils.replaceExt(basename(srcMicFn), ext))
            self.thumbPaths[MIC_PATH].append(srcMicFn)
            self.thumbPaths[MIC_THUMBS].append(micThumbFn)

            if self.picking is not None:
                micThumbFn = join(PICK_THUMBS, pwutils.replaceExt(basename(srcMicFn), ext))
                self.thumbPaths[PICK_PATH].append(srcMicFn)
                self.thumbPaths[PICK_THUMBS].append(micThumbFn)

            shiftPlot = (getattr(mic, 'plotCart', None) or getattr(mic, 'plotGlobal', None))
            if shiftPlot is not None:
                shiftPath = "" if shiftPlot is None else abspath(shiftPlot.getFileName())
                shiftCopy = "" if shiftPlot is None else join(SHIFT_THUMBS,
                                                              pwutils.replaceExt(basename(shiftPath), ext))
                self.thumbPaths[SHIFT_PATH].append(shiftPath)
                self.thumbPaths[SHIFT_THUMBS].append(shiftCopy)
            else:
                if SHIFT_PATH in self.thumbPaths:
                    self.thumbPaths.pop(SHIFT_PATH, None)
                if SHIFT_THUMBS in self.thumbPaths:
                    self.thumbPaths.pop(SHIFT_THUMBS, None)

            self.thumbPaths[MIC_ID].append(micId)

            if self.ctfProtocol is None:

                def getMicPSDPath(mic):
                    if hasattr(mic, 'psdJpeg'):
                        return mic.psdJpeg.getFileName()
                    elif hasattr(mic, 'psdCorr'):
                        return mic.psdCorr.getFileName()
                    else:
                        return None

                psdPath = getMicPSDPath(mic)
                if psdPath is not None:
                    psdThumb = join(
                        PSD_THUMBS,
                        pwutils.replaceExt(basename(psdPath), ext)
                    )
                    self.thumbPaths[PSD_THUMBS].append(psdThumb)
                    self.thumbPaths[PSD_PATH].append(psdPath)
                else:
                    if PSD_THUMBS in self.thumbPaths:
                        self.thumbPaths.pop(PSD_THUMBS, None)
                    if PSD_PATH in self.thumbPaths:
                        self.thumbPaths.pop(PSD_PATH, None)
    
    def plotParticlePicking(self):
        """
        Function to plot 2D particle Picking
        """
        coord = self.getCoordset()
        boxsize = self.getboxsice()
        mic = self.getCoordset().getMicrographs()
        coordinatesDict = {}
        i = 0
        numMics = len(self.thumbPaths[MIC_PATH])

        for micrograph in mic:
            if i <= numMics:
                repPath = join(self.reportDir, self.thumbPaths[MIC_THUMBS][i])
                coordinatesDict[micrograph.getMicName()] = {'path': repPath, 'Xdim': micrograph.getXDim(),
                                                            'Ydim': micrograph.getYDim()}
            i = i+1
            
        for coordinate in coord: # for each micrograph, get its coordinates
            if coordinate.getMicName() in coordinatesDict:
                coordinatesDict[coordinate.getMicName()].setdefault('coords', []).append([coordinate.getX(), coordinate.getY()])
             
        for micrograph, values in coordinatesDict.items(): # draw coordinates in micrographs jpgs
            if 'coords' in values:
                image = ImagePIL.open(values['path']).convert('RGB')
                W_mic = values['Xdim']
                H_mic = values['Ydim']
                W_jpg, H_jpg = image.size
                draw = ImageDraw.Draw(image)
                r = int(boxsize)/2
                border_color = (0, 255, 0)  # Set the border color here
                for coord in values['coords']:
                    x = coord[0] * (W_jpg / W_mic)
                    y = coord[1] * (H_jpg / H_mic)
                    draw.ellipse((x - r, y - r, x + r, y + r), outline=border_color)
                image.save(values['path'], quality=95)

    def generateReportImages(self, firstThumbIndex=0, micScaleFactor=6):
        """ Function to generate thumbnails for the report. Uses data from
        self.thumbPaths.

        ===== Params =====
        - firstThumbIndex: index from which we start generating thumbnails
        - micScaleFactor: how much to reduce in size the micrographs.

        """
        ih = ImageHandler()

        numMics = len(self.thumbPaths[MIC_PATH])

        for i in range(firstThumbIndex, numMics):
            print('Generating images for mic %d' % (i+1))
            # mic thumbnails
            dstImgPath = join(self.reportDir, self.thumbPaths[MIC_THUMBS][i])

            if not exists(dstImgPath):
                if self.micThumbSymlinks:
                    pwutils.copyFile(self.thumbPaths[MIC_PATH][i], dstImgPath)
                else:
                    ih.convert(self.thumbPaths[MIC_PATH][i], pwutils.replaceExt(dstImgPath, "jpg"))

            # shift plots
            if SHIFT_THUMBS in self.thumbPaths:
                dstImgPath = join(self.reportDir, self.thumbPaths[SHIFT_THUMBS][i])
                if not exists(dstImgPath):
                    pwutils.copyFile(self.thumbPaths[SHIFT_PATH][i], dstImgPath)

            # Psd thumbnails
            # If there ARE thumbnail for the PSD (no ctf protocol and
            # moviealignment hasn't computed it
            if PSD_THUMBS in self.thumbPaths:
                if self.ctfProtocol is None:
                    srcImgPath = self.thumbPaths[PSD_PATH][i]
                    dstImgPath = join(self.reportDir, self.thumbPaths[PSD_THUMBS][i])
                    if not exists(dstImgPath) and srcImgPath is not None:
                        if srcImgPath.endswith('psd'):
                            psdImg1 = ih.read(srcImgPath)
                            psdImg1.convertPSD()
                            psdImg1.write(dstImgPath)
                            ih.convert(dstImgPath, pwutils.replaceExt(dstImgPath, "jpg"))
                        else:
                            pwutils.copyFile(srcImgPath, dstImgPath)
                else:
                    dstImgPath = join(self.reportDir, self.thumbPaths[PSD_THUMBS][i])
                    if not exists(dstImgPath):
                        ih.convert(self.thumbPaths[PSD_PATH][i], pwutils.replaceExt(dstImgPath, "jpg"))

        return

    def processDefocusValues(self, defocusList):
        maxDefocus = self.protocol.maxDefocus.get()*1e-4
        minDefocus = self.protocol.minDefocus.get()*1e-4
        # Convert defocus values to microns
        defocusList = [i*1e-4 for i in defocusList]
        edges = np.arange(0, maxDefocus+DEFOCUS_HIST_BIN_WIDTH, DEFOCUS_HIST_BIN_WIDTH)
        edges = np.insert(edges[edges > minDefocus], 0, minDefocus)
        values, binEdges = np.histogram(defocusList, bins=edges, range=(minDefocus, maxDefocus))
        belowThresh = 0
        aboveThresh = 0
        labels = ["%0.1f-%0.1f" % (x[0], x[1]) for x in zip(binEdges, binEdges[1:])]
        for v in defocusList:
            if v < minDefocus:
                belowThresh += 1
            elif v > maxDefocus:
                aboveThresh += 1
        zipped = list(zip(values, labels))
        zipped[:0] = [(belowThresh, "0-%0.1f" % minDefocus)]
        # TODO unresolved method for class Iterator in python3
        # zipped.append((aboveThresh, "> %0.1f" % (maxDefocus)))

        return zipped

    def rateCalculation(self, protocol):
        statusRate = ''
        if protocol == 'importMovies':
            itemsAdded = self.itemsAddedMovies
            diffItemsAdded = self.diffItemsAddedMovies
        elif protocol == 'CTF':
            itemsAdded = self.itemsAddedCTF
            diffItemsAdded = self.diffItemsAddedCTF
        elif protocol == 'Align':
            itemsAdded = self.itemsAddedAlign
            diffItemsAdded = self.diffItemsAddedAlign
        try:
            diffItemsAdded.append(float(itemsAdded[-1] - itemsAdded[-2]))
            medianDiffItems = mean(diffItemsAdded[:-1])
            threshold = self.thresholdRate * medianDiffItems
            if medianDiffItems + threshold < diffItemsAdded[-1]:
                statusRate = '<b> ↑ </b>'
                #statusRate = '<b style="color:#15c51f";> ↑ </b>' #Why does it not work???
            elif medianDiffItems - threshold > diffItemsAdded[-1]:
                statusRate = '<b> ↓  </b>'
            else:
                statusRate = '<b> --  </b>'
            rateFreq = round(diffItemsAdded[-1] * self.one_minute_freq_operator, 2)
            rate, statusRate = self.estimateTimeRate(rateFreq, statusRate)
            # print('itemsAdded: {}\ndiffItemsAdded: {}\nmedianDiffItems: {} threshold:{}\nrateFreq: {}, rate: {}, statusRate: {}\n'.format(
            #     itemsAdded, diffItemsAdded, medianDiffItems, threshold, rateFreq, rate, statusRate))

            return rate, statusRate
        except Exception as e:
            #print('e: {}'.format(e))
            return '-', ' '

    def estimateTimeRate(self, diffItem, statusRate):
        rate1m = round(diffItem * self.one_minute_freq_operator, 2)
        rate5m = round(diffItem * self.five_minute_freq_operator, 2)
        if round(rate1m, 2) == 0.00 or round(rate5m, 1) == 0.00:
            print('ZERO')
            rate = ''
            statusRate = 'No items added last {} secs'.format(self.refreshSecs)
        else:
            rate = str(rate1m) + ' items/min'
        #rate = str(rate5m) + ' items/5 mins'
        return rate, statusRate

    def getTimeSeries(self, data):
        from .protocol_monitor_ctf import (PHASE_SHIFT, TIME_STAMP,
                                           DEFOCUS_U, RESOLUTION)

        # Get timeStamp
        ts = data[TIME_STAMP]
        timeSeries = dict()

        # Get phaseShift
        phaseShiftSerie = data[PHASE_SHIFT]
        phaseShiftSerie = list(zip(ts, phaseShiftSerie))
        # Add it to the series
        timeSeries[PHASE_SHIFT] = phaseShiftSerie

        # Get defocusU is coming in Å, reduce it to μm
        defocusSerie = data[DEFOCUS_U]
        defocusSerie = [i * 1e-4 for i in defocusSerie]

        defocusSerie = list(zip(ts, defocusSerie))
        # Add it to the series
        timeSeries[DEFOCUS_U] = defocusSerie

        # Get Resolution
        resSerie = data[RESOLUTION]
        resSerie = list(zip(ts, resSerie))
        # Add it to the series
        timeSeries[RESOLUTION] = resSerie

        return timeSeries

    def getResolutionHistogram(self, resolutionValues):
        if len(resolutionValues) == 0:
            return []
        maxValue = int(np.ceil(max(resolutionValues)))
        edges = np.append(np.arange(0, maxValue, RESOLUTION_HIST_BIN_WIDTH), maxValue)
        values, binEdges = np.histogram(resolutionValues, bins=edges, range=(0, maxValue))
        return list(zip(values, binEdges))

    def generate(self, finished):
        self.movieStatus = "-"
        reportTemplate = self.getHTMLReportText()

        if not reportTemplate:
            raise Exception("HTML template file '%s' not found. "
                            % self.template)

        project = self.protocol.getProject()
        projName = project.getShortName()
        acquisitionLines = ''
        self.provider.refreshObjects()

        for item in self.provider.acquisition:
            if not acquisitionLines == '':
                acquisitionLines += ','

            acquisitionLines += '{propertyName:"%s", propertyValue:"%s"}' % item
        protocolName = ''
        runLines = ''
        wasProtocol = None
        for obj in self.provider.getObjects():
            # If it's a protocol
            isProtocol = True if obj.name else False

            if isProtocol:
                protocolName = obj.name
                if runLines != '':
                    runLines += ']},'
                runLines += '{protocolName: "%s", output:[' % obj.name
            else:
                try:
                    if not wasProtocol:
                        runLines += ','
                    if obj.output.find('outputMovies') != -1 and \
                            protocolName.find("import movies") != -1:#TODOO: si cambia el nombre del protocolo ya no entra
                        self.itemsAddedMovies.append(obj.outSize)
                        rate, statusRate = self.rateCalculation('importMovies')
                    elif obj.output.find('outputCTF') != -1 and \
                        protocolName.find("CTF") != -1 or \
                            protocolName.find("ctf") != -1:
                        self.itemsAddedCTF.append(obj.outSize)
                        rate, statusRate = self.rateCalculation('CTF')
                    elif protocolName.find("Align") != -1 or\
                        protocolName.find("align") != -1:
                        if obj.output.find("outputMicrographs") != -1:
                            #print('obj.output: {}'.format(obj.output))
                            self.itemsAddedAlign.append(obj.outSize)
                        rate, statusRate = self.rateCalculation('Align')
                    else:
                        break
                    runLines += '{name: "%s",  size: "%s", rate: "%s"}' % (
                        obj.output,
                        obj.outSize,
                        str(statusRate) + ' ' + str(rate))
                except Exception as e:
                    print(e)

            wasProtocol = isProtocol
        # End the runLines JSON object
        runLines += ']}'
        print(runLines, "\n")
        # Ctf monitor chart data
        data = {} if self.ctfMonitor is None else self.ctfMonitor.getData()

        if data:
            numMicsDone = len(self.thumbPaths[PSD_THUMBS])
            numMics = len(data[PSD_PATH])
            numMicsToDo = numMics - numMicsDone
            self.getThumbPaths(ctfData=data, thumbsDone=numMicsDone, micIdSet=data['idValues'])

            if len(data['defocusU']) < 100:
                data['defocusCoverage'] = self.processDefocusValues(data['defocusU'])
            else:
                data['defocusCoverage'] = self.processDefocusValues(data['defocusU'][:-50])
                data['defocusCoverageLast50'] = self.processDefocusValues(data['defocusU'][-50:])

            data['resolutionHistogram'] = self.getResolutionHistogram(data['resolution'])

            data['timeSeries'] = self.getTimeSeries(data)

        else:
            # Thumbnails for Micrograph Table
            numMicsDone = len(self.thumbPaths[MIC_THUMBS])
            self.getThumbPaths(thumbsDone=numMicsDone)
            numMics = len(self.thumbPaths[MIC_PATH])
            numMicsToDo = numMics - numMicsDone

        if numMicsToDo <= 10:
            # we have few new images, eg streaming mode, generate thumbnails now
            self.generateReportImages(firstThumbIndex=numMicsDone)
        else:
            # we have many images, generate thumbs in a separate process
            process = multiprocessing.Process(target=self.generateReportImages,
                                              args=(numMicsDone,))
            process.start()

        # send over only thumbnails of the mics that have been fully processed
        self.thumbsReady = self.checkNewThumbsReady()
        thumbsLoading = numMics - self.thumbsReady
        for k in [MIC_THUMBS, SHIFT_THUMBS, PSD_THUMBS]:
            if k in self.thumbPaths:
                data[k] = self.thumbPaths[k][:self.thumbsReady] + ['']*thumbsLoading

        data[MIC_ID] = self.thumbPaths[MIC_ID]

        reportFinished = self.thumbsReady == numMics

        if data:
            self.plotParticlePicking()

        def convert(o):
            if isinstance(o, np.int64): return int(o)
            raise TypeError

        ctfData = json.dumps(data, default=convert)

        # Movie gain monitor chart data
        data = [] if self.movieGainMonitor is None else self.movieGainMonitor.getData()

        movieGainData = json.dumps(data)

        # system monitor chart data
        data = self.sysMonitor.getData()
        systemData = json.dumps(data, default=convert)
        tnow = datetime.now()
        args = {'projectName': projName,
                'startTime': pwutils.dateStr(project.getCreationTime(), secs=True),
                'dateStr': pwutils.prettyTime(dt=tnow, secs=True),
                'projectDuration': pwutils.prettyDelta(tnow-project.getCreationTime()),
                'projectStatus': "FINISHED" if finished else "RUNNING",
                'scipionVersion': os.environ['SCIPION_VERSION'],
                'acquisitionLines': acquisitionLines,
                'runLines': runLines,
                'ctfData': ctfData,
                'movieGainData': movieGainData,
                'systemData': systemData,
                'refresh': self.refreshSecs
                }

        self.info("Writing report html to: %s" % abspath(self.reportPath))
        pwutils.cleanPath(self.reportPath)
        reportFile = open(self.reportPath, 'w', encoding="utf-8")
        reportTemplate = reportTemplate % args
        reportFile.write(reportTemplate)
        reportFile.close()

        if self.publishCmd:
            self.info("Publishing the report:")
            cmd = self.publishCmd % {'REPORT_FOLDER': self.reportDir}
            self.info(cmd)
            p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE)
            output, err = p.communicate()
            self.info('{}\n'.format(output.decode("utf-8")))
            if err.decode("utf-8") != '':
                self.info('Error publishing the report: {}'.format(err.decode("utf-8") ))
        return reportFinished
