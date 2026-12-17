# -*- coding: utf-8 -*-
import os
import arcpy
import numpy as np
import re
from arcpy import env
arcpy.env.addOutputsToMap = False
import sys
import time
import traceback
import bisect
from scipy.spatial import cKDTree
from datetime import timedelta
from scipy.interpolate import RegularGridInterpolator
import site
from matplotlib.animation import FuncAnimation
from matplotlib.widgets import Button, Slider
import matplotlib.pyplot as plt


user_site = site.getusersitepackages()
if user_site not in sys.path:
    sys.path.append(user_site)

def import_or_install(pkg_names):
    import importlib
    import site
    import tkinter as tk
    from tkinter import messagebox
    import subprocess
    imported = {}

    for pkg in pkg_names:
        # Check user site-packages
        user_site = site.getusersitepackages()
        if user_site not in sys.path:
            sys.path.append(user_site)
        candidate = os.path.join(user_site, pkg)
        try:
            imported[pkg] = importlib.import_module(pkg)
            continue
        except ImportError:
            pass

        if os.path.isdir(candidate):
            sys.path.insert(0, user_site)
            try:
                imported[pkg] = importlib.import_module(pkg)
                continue
            finally:
                sys.path.pop(0)

        root = tk.Tk()
        root.withdraw()  # hide main window
        # Not found: prompt user with tkinter
        msg = f"The library '{pkg}' is not installed.\nInstall now using ArcGIS Pro Python?"
        if messagebox.askokcancel("Missing Library", msg):
            propy_path = r"C:\Progra~1\ArcGIS\Pro\bin\Python\scripts\propy.bat"
            cmd = [propy_path, "-m", "pip", "install"] + pkg_names
            subprocess.check_call(cmd)
            # Try import again
            imported[pkg] = importlib.import_module(pkg)
        else:
            raise ImportError(f"{pkg} not installed and user declined installation.")

    return imported

def statusUpdate(message,tic):
    arcpy.AddMessage("%d seconds: %s" % (time.time()-tic, message))
    arcpy.SetProgressorLabel(message)

def getAvailableFilename(filepath):
    if arcpy.Exists(filepath):
        i = 1
        while arcpy.Exists(filepath + "%d" % i):
            i += 1
        return filepath + "%d" % i
    else: 
        return filepath
 
class Toolbox(object):
    def __init__(self):
        self.label =  "Tools for Mike Urban Flood"
        self.alias  = "Tools for Mike Urban Flood"

        # List of tool classes associated with this toolbox
        self.tools = [InterpolateToMesh, DFSUFloodStatisticsToRaster, DFSUToRaster, DFSUPlumeStatistics, DFSUToPolygons, DFS2ToRaster, CutFromMesh, CutFromDFSU, MeshToTIN, PlotDFSUProfile, PlotLatLinkOutflow]

    
        
class InterpolateToMesh(object):
    def __init__(self):
        self.label       = "Interpolate DHM to DFSU (ArcGIS Pro only)"
        self.description = "Interpolate DHM to DFSU (ArcGIS Pro only)"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        DHMFile = arcpy.Parameter(
            displayName="Raster of terrain elevation",
            name="DHMFile",
            datatype="DERasterDataset",
            parameterType="Required",
            direction="Input")
        
        MeshFile = arcpy.Parameter(
            displayName="Input Mesh File",
            name="MeshFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        MeshFile.filter.list = ["mesh"]
        
        MeshFileOutput = arcpy.Parameter(
            displayName="Output Mesh File with elevations interpolated",
            name="MeshFileOutput",
            datatype="File",
            parameterType="Required",
            direction="Output")
        MeshFileOutput.filter.list = ["mesh"]
        
        parameters = [DHMFile, MeshFile, MeshFileOutput]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        if parameters[1].ValueAsText and not parameters[2].ValueAsText:
            parameters[2].value = parameters[1].ValueAsText.replace(".mesh","_interp.mesh")

        for p in [parameters[0], parameters[1]]:
            if p.valueAsText:
                p.value = p.valueAsText.replace('"', '')
        return

    def updateMessages(self, parameters): #optional
            
        return

    def execute(self, parameters, messages):
        tic = time.time()
        arcpy.AddMessage(parameters[2].Value)
        arcpy.AddMessage(type(parameters[2].Value))
        DHMFile = parameters[0].valueAsText
        MeshFile = parameters[1].valueAsText
        MeshFileOutput = parameters[2].valueAsText

        statusUpdate("Reading Mesh",tic)
        libs = import_or_install(["mikeio"])
        mikeio = libs["mikeio"]
        dfs = mikeio.dfsu.Mesh(MeshFile)

        statusUpdate("Reading Mesh: Getting Node Coordinates",tic)
        data = dfs.node_coordinates

        statusUpdate("Reading Raster",tic)
        DHMRaster = np.flip(arcpy.RasterToNumPyArray(DHMFile, nodata_to_value = 0),axis=0)

        DHMRasterInfo = np.array([float(arcpy.GetRasterProperties_management(DHMFile,"LEFT")[0].replace(",",".")),
                   float(arcpy.GetRasterProperties_management(DHMFile,"BOTTOM")[0].replace(",",".")),
                   float(arcpy.GetRasterProperties_management(DHMFile,"CELLSIZEX")[0].replace(",",".")),
                   float(arcpy.GetRasterProperties_management(DHMFile,"CELLSIZEY")[0].replace(",","."))])

        raster = arcpy.Raster(DHMFile)
        lower_left_corner = arcpy.Point(raster.extent.XMin, raster.extent.YMin)
        DHMRasterXs = lower_left_corner.X + np.arange(raster.width)*raster.meanCellWidth + raster.meanCellWidth/2
        DHMRasterYs = lower_left_corner.Y + np.arange(raster.height)*raster.meanCellHeight + raster.meanCellHeight/2

        # DHMRasterXs = np.arange(DHMRasterInfo[0],DHMRasterInfo[0]+DHMRaster.shape[1]*DHMRasterInfo[2],float(DHMRasterInfo[2])).astype(float)
        # DHMRasterYs = np.arange(DHMRasterInfo[1],DHMRasterInfo[1]+DHMRaster.shape[0]*DHMRasterInfo[3],float(DHMRasterInfo[3])).astype(float)

        interp = RegularGridInterpolator((DHMRasterYs+raster.meanCellHeight, DHMRasterXs+raster.meanCellWidth), DHMRaster)

        # DHMRasterX, DHMRasterY = np.meshgrid(DHMRasterXs,DHMRasterYs)
        # DHMRasterXsFlat = DHMRasterX.flatten()
        # DHMRasterYsFlat = DHMRasterY.flatten()
        # DHMRasterFlat = DHMRaster.flatten()

        # idx = np.where(DHMRasterFlat!=0)
        # DHMRasterXsFlatSparse = DHMRasterXsFlat[idx]
        # DHMRasterYsFlatSparse = DHMRasterYsFlat[idx]
        # DHMRasterFlatSparse = DHMRasterFlat[idx]

        tic = time.time()
        bedLevelFlat = np.zeros((data.shape[0]),dtype = np.float64)

        statusUpdate("Interpolating raster to mesh (nearest neighbor)",tic)
        bedLevelFlat = interp(data[:,[1,0]])
        # for row in range(int(len(bedLevelFlat))):
        #     try:
        #         bedLevelFlat[row] = interp([bisect.bisect_left(DHMRasterYs, data[row,1]),bisect.bisect_left(DHMRasterXs, data[row,0])]
        #     except Exception as e:
        #         bedLevelFlat[row] = 0

        statusUpdate("Saving mesh",tic)
        dfs.zn = bedLevelFlat
        dfs.write(MeshFileOutput)
        return

class DFSUFloodStatisticsToRaster(object):
    def __init__(self):
        self.label       = "Convert DFSU Flood Statistics to Raster (ArcGIS Pro only)"
        self.description = "Convert DFSU Flood Statistics to Raster (ArcGIS Pro only)"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        DFSUFile = arcpy.Parameter(
            displayName="Input DFSU File",
            name="DFSUFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        DFSUFile.filter.list = ["dfsu"]
        
        DFSUField = arcpy.Parameter(
            displayName="DFSU field to export",
            name="DFSUField",
            datatype="String",
            parameterType="Optional",
            direction="Input")
        
        RasterFileOutput = arcpy.Parameter(
            displayName="Output Raster File",
            name="RasterFileOutput",
            datatype="File",
            parameterType="Required",
            direction="Output")
        RasterFileOutput.filter.list = ["tif"]
        
        clip_layers = arcpy.Parameter(
            displayName="Layers to clip dfsu by (e.g. set all raster cells inside building shapefile to NoData",
            name="clip_layers",
            multiValue="true",
            datatype="GPFeatureLayer",
            parameterType="Optional",
            category="Additional Settings",
            direction="Input")
        clip_layers.filter.list = ["Polygon"]
        
        searchDistance = arcpy.Parameter(
            displayName="Search Distance to find nearest neighbor",
            name="searchDistance",
            datatype="GPDouble",
            parameterType="Required",
            category="Additional Settings",
            direction="Input")
        searchDistance.value = 6.0
        
        raster_cell_size = arcpy.Parameter(
            displayName="Output Raster Cell Size",
            name="raster_cell_size",
            datatype="GPDouble",
            parameterType="Required",
            category="Additional Settings",
            direction="Input")
        raster_cell_size.value = 1.0
        
        parameters = [DFSUFile, DFSUField, RasterFileOutput, clip_layers, searchDistance, raster_cell_size]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        for p in [parameters[0], parameters[2], parameters[3]]:
            if p.valueAsText and '"' in p.valueAsText:
                p.value = p.valueAsText.replace('"', '')

        if parameters[0].altered:
            libs = import_or_install(["mikeio"])
            mikeio = libs["mikeio"]
            dfs = mikeio.dfsu.Dfsu2DH(parameters[0].valueAsText)
            statusUpdate(dfs.items,1)
            parameters[1].filter.list = [item.name for item in dfs.items]

        return

    def updateMessages(self, parameters): #optional
        if parameters[0].ValueAsText and not parameters[2].ValueAsText:
            parameters[2].Value = parameters[0].ValueAsText.replace(".dfsu",".tif")
        
        return

    def execute(self, parameters, messages):
        import os
        import time

        import arcpy
        import numpy as np

        tic = time.time()

        def elapsed(label):
            arcpy.AddMessage(f"[TIME] {label}: {time.time() - tic:.2f} s")

        DFSUFile = parameters[0].valueAsText
        DFSUField = parameters[1].valueAsText
        RasterFileOutput = parameters[2].valueAsText
        clip_layers = parameters[3].valueAsText
        searchDistance = parameters[4].Value
        raster_cell_size = parameters[5].Value

        arcpy.env.overwriteOutput = True

        # ---------------------------------------------------------
        # Read clip layers
        # ---------------------------------------------------------

        clip_shapes = []

        if clip_layers:
            clip_layers_list = clip_layers.split(";")

            statusUpdate("Reading Clip Layers", tic)

            for clip_layer in clip_layers_list:

                clip_layer = clip_layer.replace("'", "")

                arcpy.AddMessage(clip_layer)

                clip_layer_dissolved = arcpy.Dissolve_management(
                    clip_layer,
                    os.path.join(
                        "in_memory",
                        os.path.splitext(
                            os.path.basename(clip_layer).replace(" ", "")
                        )[0]
                    )
                )[0]

                with arcpy.da.SearchCursor(
                        clip_layer_dissolved,
                        ["SHAPE@"]
                ) as cursor:

                    for row in cursor:
                        clip_shapes.append(row[0])

        arcpy.AddMessage(
            f"[METRIC] Clip polygons: {len(clip_shapes):,}"
        )

        elapsed("Reading clip layers")

        # ---------------------------------------------------------
        # Read DFSU
        # ---------------------------------------------------------

        statusUpdate("Reading DFSU file", tic)

        libs = import_or_install(["mikeio"])
        mikeio = libs["mikeio"]

        dfs = mikeio.dfsu.Dfsu2DH(DFSUFile)

        arcpy.AddMessage(
            f"[METRIC] DFSU elements: "
            f"{dfs.geometry.element_coordinates.shape[0]:,}"
        )

        arcpy.AddMessage(
            f"[METRIC] DFSU items: {len(dfs.items)}"
        )

        # ---------------------------------------------------------
        # Get element coordinates
        # ---------------------------------------------------------

        statusUpdate("Retrieving element coordinates from DFSU file", tic)

        element_coordinates = dfs.geometry.element_coordinates

        arcpy.AddMessage(
            f"[METRIC] Element coordinate array: "
            f"{element_coordinates.shape}, "
            f"dtype={element_coordinates.dtype}"
        )

        elapsed("Retrieving element coordinates")

        # ---------------------------------------------------------
        # Read requested DFSU field
        # ---------------------------------------------------------

        item_indices = [
            i
            for i, item in enumerate(dfs.items)
            if DFSUField == item.name
        ]

        if not item_indices:
            raise ValueError(
                f"Could not find DFSU field '{DFSUField}'"
            )

        arcpy.AddMessage(
            f"[METRIC] Matching DFSU field indices: {item_indices}"
        )

        dfs_read = dfs.read(items=item_indices)

        dfs_read_data = dfs_read.to_numpy()

        arcpy.AddMessage(
            f"[METRIC] DFSU data array: "
            f"{dfs_read_data.shape}, "
            f"dtype={dfs_read_data.dtype}"
        )

        np.nan_to_num(
            dfs_read_data,
            copy=False
        )

        coords = element_coordinates[:, :2]
        vals = dfs_read_data[0, 0, :]

        arcpy.AddMessage(
            f"[METRIC] Interpolation points: {len(coords):,}"
        )

        arcpy.AddMessage(
            f"[METRIC] Interpolation values: {len(vals):,}"
        )

        arcpy.AddMessage(
            f"[METRIC] Value range: "
            f"{vals.min():.3f} → {vals.max():.3f}"
        )

        elapsed("Reading DFSU + preparing data")

        # ---------------------------------------------------------
        # Raster grid
        # ---------------------------------------------------------

        statusUpdate("Preparing interpolation", tic)

        x_limit = [
            np.min(coords[:, 0]) - searchDistance,
            np.max(coords[:, 0]) + searchDistance
        ]

        y_limit = [
            np.min(coords[:, 1]) - searchDistance,
            np.max(coords[:, 1]) + searchDistance
        ]

        raster_xs_vector = np.arange(
            x_limit[0],
            x_limit[1],
            raster_cell_size
        )

        raster_ys_vector = np.arange(
            y_limit[0],
            y_limit[1],
            raster_cell_size
        )

        raster_x, raster_y = np.meshgrid(
            raster_xs_vector,
            raster_ys_vector
        )

        arcpy.AddMessage(
            f"[METRIC] Raster X cells: "
            f"{len(raster_xs_vector):,}"
        )

        arcpy.AddMessage(
            f"[METRIC] Raster Y cells: "
            f"{len(raster_ys_vector):,}"
        )

        arcpy.AddMessage(
            f"[METRIC] Total raster cells: "
            f"{raster_x.size:,}"
        )

        elapsed("Preparing raster grid")

        # ---------------------------------------------------------
        # KD-tree nearest-element interpolation
        # ---------------------------------------------------------

        statusUpdate("Building KD-tree", tic)

        from scipy.spatial import cKDTree

        tree = cKDTree(coords)

        elapsed("Building KD-tree")

        statusUpdate("Mapping raster cells to DFSU elements", tic)

        # Flatten raster coordinates without creating an additional
        # Nx2 copy through np.column_stack where possible.
        raster_points = np.column_stack(
            (
                raster_x.ravel(),
                raster_y.ravel()
            )
        )

        arcpy.AddMessage(
            f"[METRIC] Raster query points: "
            f"{len(raster_points):,}"
        )

        query_tic = time.time()

        distances, nearest_indices = tree.query(
            raster_points,
            distance_upper_bound=searchDistance,
            workers=-1
        )

        arcpy.AddMessage(
            f"[TIME] KD-tree query: "
            f"{time.time() - query_tic:.2f} s"
        )

        # ---------------------------------------------------------
        # Convert nearest-element result to raster
        # ---------------------------------------------------------

        # cKDTree returns len(coords) for points where no neighbour
        # was found within distance_upper_bound.
        valid = nearest_indices < len(vals)

        raster_values = np.zeros(
            len(raster_points),
            dtype=vals.dtype
        )

        raster_values[valid] = vals[
            nearest_indices[valid]
        ]

        raster_depth = raster_values.reshape(
            raster_x.shape
        )

        arcpy.AddMessage(
            f"[METRIC] Raster cells assigned: "
            f"{np.count_nonzero(valid):,} "
            f"({100 * np.count_nonzero(valid) / len(valid):.1f}%)"
        )

        arcpy.AddMessage(
            f"[METRIC] Raster cells without DFSU element: "
            f"{np.count_nonzero(~valid):,}"
        )

        elapsed("KD-tree interpolation")

        # ---------------------------------------------------------
        # Clip mask
        # ---------------------------------------------------------

        if clip_shapes:

            statusUpdate("Applying Clip Layers", tic)

            from matplotlib.path import Path

            mask = np.zeros(
                raster_x.shape,
                dtype=bool
            )

            # Reuse the raster coordinate arrays.
            # This is the only large Nx2 array required for clipping.
            xy = np.column_stack(
                (
                    raster_x.ravel(),
                    raster_y.ravel()
                )
            )

            arcpy.AddMessage(
                f"[METRIC] Clip query points: "
                f"{len(xy):,}"
            )

            polygon_number = 0

            for polygon in clip_shapes:

                for part in polygon:

                    vertices = np.array([
                        [p.X, p.Y]
                        for p in part
                        if p
                    ])

                    if len(vertices) < 3:
                        continue

                    path = Path(vertices)

                    mask |= path.contains_points(
                        xy
                    ).reshape(raster_x.shape)

                    polygon_number += 1

            arcpy.AddMessage(
                f"[METRIC] Clip polygon parts: "
                f"{polygon_number:,}"
            )

            arcpy.AddMessage(
                f"[METRIC] Cells clipped: "
                f"{np.count_nonzero(mask):,} "
                f"({100 * np.count_nonzero(mask) / mask.size:.1f}%)"
            )

            raster_depth[mask] = 0

            elapsed("Applying clip mask")

        # ---------------------------------------------------------
        # Save raster
        # ---------------------------------------------------------

        statusUpdate("Saving Raster", tic)

        raster = arcpy.NumPyArrayToRaster(
            np.flipud(raster_depth),
            lower_left_corner=arcpy.Point(
                x_limit[0],
                y_limit[0]
            ),
            x_cell_size=raster_cell_size,
            y_cell_size=raster_cell_size,
            value_to_nodata=0
        )

        raster.save(RasterFileOutput)

        elapsed("Saving raster")
        return
        
class DFSUToRaster(object):
    def __init__(self):
        self.description = "Convert DFSU to Raster (ArcGIS Pro only)"
        self.label       = "Convert DFSU to Raster (ArcGIS Pro only)"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        DFSUFile = arcpy.Parameter(
            displayName="Input DFSU File",
            name="DFSUFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        DFSUFile.filter.list = ["dfsu"]
        
        DFSUFields = arcpy.Parameter(
            displayName="DFSU field to export",
            name="DFSUFields",
            datatype="String",
            multiValue="true",
            parameterType="Optional",
            direction="Input")
            
        DFSUFieldSummary = arcpy.Parameter(
            displayName="DFSU field statistics",
            name="DFSUFieldSummary",
            datatype="String",
            parameterType="Optional",
            direction="Input")
        DFSUFieldSummary.filter.list = ["Max","Last Timestep","Specific Timestep"]
        
        DFSUFieldTimeStep = arcpy.Parameter(
            displayName="Timestep from DFSU File to export",
            name="DFSUFieldTimeStep",
            datatype="String",
            multiValue="true",
            parameterType="Optional",
            direction="Input")
        
        RasterOutputFolder = arcpy.Parameter(
            displayName="Output Folder",
            name="RasterFileOutput",
            datatype="DEFolder",
            parameterType="Required",
            direction="Input")
        
        clip_layers = arcpy.Parameter(
            displayName="Layers to clip dfsu by (e.g. set all raster cells inside building shapefile to NoData",
            name="clip_layers",
            multiValue="true",
            datatype="GPFeatureLayer",
            parameterType="Optional",
            category="Additional Settings",
            direction="Input")
        clip_layers.filter.list = ["Polygon"]
        
        searchDistance = arcpy.Parameter(
            displayName="Search Distance to find nearest neighbor",
            name="searchDistance",
            datatype="GPDouble",
            parameterType="Required",
            category="Additional Settings",
            direction="Input")
        searchDistance.value = 6.0
        
        raster_cell_size = arcpy.Parameter(
            displayName="Output Raster Cell Size",
            name="raster_cell_size",
            datatype="GPDouble",
            parameterType="Required",
            category="Additional Settings",
            direction="Input")
        raster_cell_size.value = 1.0
        
        parameters = [DFSUFile, DFSUFields, DFSUFieldSummary, DFSUFieldTimeStep, RasterOutputFolder, clip_layers, searchDistance, raster_cell_size]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        if parameters[0].altered:
            libs = import_or_install(["mikeio"])
            mikeio = libs["mikeio"]
            dfs = mikeio.dfsu.Dfsu2DH(parameters[0].valueAsText)
            items = [item.name for item in dfs.items]
            if "Surface elevation" in items and not 'Total water depth' in items:
                items.append('Total water depth (derived)')
            parameters[1].filter.list = items
            if parameters[2].ValueAsText == "Specific Timestep":
                parameters[3].filter.list = [str(dfs.start_time+timedelta(seconds=dfs.timestep*i)) for i in range(dfs.n_timesteps+1)]

        return

    def updateMessages(self, parameters): #optional
        if parameters[0].ValueAsText and not parameters[4].ValueAsText:
            parameters[4].Value = os.path.dirname(parameters[0].ValueAsText)
        
        return

    def execute(self, parameters, messages):
        tic = time.time()
        DFSUFile = parameters[0].valueAsText
        DFSUFields = parameters[1].valueAsText
        DFSUFieldSummary = parameters[2].valueAsText
        DFSUFieldTimeStep = parameters[3].valueAsText
        RasterOutputFolder = parameters[4].valueAsText
        clip_layers = parameters[5].valueAsText
        searchDistance = parameters[6].Value
        raster_cell_size = parameters[7].Value
        DFSUFields = DFSUFields.split(";")
        derived_depth = False
        for field_i in range(len(DFSUFields)):
            DFSUFields[field_i] = DFSUFields[field_i].replace("'","")
            if DFSUFields[field_i] == "Total water depth (derived)":
                DFSUFields[field_i] = "Surface elevation"
                derived_depth = True
                derived_depth_field_i = field_i

        clip_shapes = []
        if clip_layers:
            clip_layers_list = clip_layers.split(";")
            statusUpdate("Reading Clip Layers")
            for clip_layer in clip_layers:
                clip_layer_dissolved = arcpy.Dissolve_management(clip_layer, os.path.join("in_memory",os.path.splitext(os.path.basename(clip_layer))[0]))[0]
                with arcpy.da.SearchCursor(clip_layer_dissolved, ["SHAPE@"]) as cursor:
                    for row in cursor:
                        clip_shapes.append(row[0])

        statusUpdate("Reading DFSU file", tic)
        dfs = mikeio.dfsu.Dfsu2DH(parameters[0].valueAsText)

        statusUpdate("Retrieving element coordinates from DFSU file", tic)
        element_coordinates = dfs.element_coordinates

        dfs_read = dfs.read(items=[i for i,item in enumerate(dfs.items) if item.name in DFSUFields])
        dfs_read_data = dfs_read.to_numpy()
        if derived_depth:
            dfs_read_data[derived_depth_field_i] = dfs_read_data[derived_depth_field_i] - element_coordinates[:, -1]

        for i in range(len(dfs_read_data)):
            np.nan_to_num(dfs_read_data[i], copy = False)
        #     dfs_read_data[derived_depth_field_i, :, :] = dfs_read_data[derived_depth_field_i, :, :] - element_coordinates[:, -1]

        statusUpdate("Isolating DFSU Elements with value",tic)
        elements_with_water = np.where(np.max(np.abs(dfs_read_data[0]),axis=0) > 0.01)[0] if DFSUFields[0] == "Total water depth" else np.where(np.max(np.abs(dfs_read_data[0]),axis=0))[0]
        no_elements = False if len(elements_with_water)>0 else True

        if no_elements:
            arcpy.AddError("Error: Could not find any DFSU Elements with a value different from zero")
        else:
            x_limit = [np.min(element_coordinates[elements_with_water,0]) - searchDistance,
                   np.max(element_coordinates[elements_with_water,0]) + searchDistance]
            y_limit = [np.min(element_coordinates[elements_with_water,1]) - searchDistance,
                   np.max(element_coordinates[elements_with_water,1]) + searchDistance]

            statusUpdate("Creating empty raster with extent: %d-%d and %d-%d" % (x_limit[0], x_limit[1], y_limit[0], y_limit[1]), tic)
            raster_xs_vector = np.arange(x_limit[0],x_limit[1],raster_cell_size)
            raster_ys_vector = np.arange(y_limit[0],y_limit[1],raster_cell_size)

            raster_x, raster_y = np.meshgrid(raster_xs_vector, raster_ys_vector)
            raster_depth = np.zeros(raster_x.shape)
            raster_x_flat = raster_x.flatten()
            raster_y_flat = raster_y.flatten()
            raster_depth_flat = np.zeros(raster_x.flatten().shape+tuple([len(dfs_read_data)]))

            statusUpdate("Retrieving Raster Elements near water", tic)
            arcpy.AddMessage("%d raster elements. %d elements with water" % (len(element_coordinates[elements_with_water]), len(raster_depth_flat)))
            raster_cKDTree = cKDTree(np.array((raster_x_flat, raster_y_flat)).transpose())

            idx = set()
            # for element_i, element in enumerate(element_coordinates[elements_with_water]):
            raster_points_near_water = raster_cKDTree.query_ball_point(element_coordinates[elements_with_water, :2],
                                                                       r=searchDistance)
            for points_list in raster_points_near_water:
                idx.update(points_list)

            idx_remove = []
            statusUpdate("Removing raster elements that overlap clip_layers",tic)
            if clip_layers:
                for i in idx:
                    point = arcpy.Point(raster_x_flat[i],raster_y_flat[i])
                    for clip_shape in clip_shapes:
                        if clip_shape.contains(point):
                            idx_remove.append(i)
                for i in idx_remove:
                    idx.remove(i)

            idx = list(idx)

            arcpy.CreateFeatureclass_management("in_memory", "ClipPolygon", "POLYGON")
            boundary_xy_table = dfs.geometry.boundary_polylines[1][0].xy
            polygons = arcpy.Polygon(arcpy.Array([arcpy.Point(xy[0], xy[1]) for xy in boundary_xy_table]))
            with arcpy.da.InsertCursor("in_memory\ClipPolygon", "SHAPE@") as cursor:
                cursor.insertRow([polygons])

            arcpy.CreateFeatureclass_management("in_memory", "CutPolygon", "POLYGON")
            cut_polygons = dfs.geometry.boundary_polylines[3]
            polygons = []
            for cut_polygon in cut_polygons:
                boundary_xy_table = cut_polygon.xy
                polygons.append(arcpy.Polygon(arcpy.Array([arcpy.Point(xy[0], xy[1]) for xy in boundary_xy_table])))
            with arcpy.da.InsertCursor("in_memory\CutPolygon", "SHAPE@") as cursor:
                for polygon in polygons:
                    cursor.insertRow([polygon])

            # arcpy.ddd.CreateTin(TIN, dfs.projection_string,
            #                     r"in_memory\nodes_Z Shape.Z Mass_Points; in_memory\ClipPolygon <None> Hard_Clip")

            statusUpdate("Creating KDTree",tic)
            elements_searchable = np.where((x_limit[0] < element_coordinates[:,0]) &
                                           (element_coordinates[:,0] < x_limit[1]) &
                                           (y_limit[0] < element_coordinates[:,1]) &
                                           (element_coordinates[:,1] < y_limit[1]))[0]
            dfsu_cKDTree = cKDTree(element_coordinates[:, 0:2])
            closest_elements = dfsu_cKDTree.query(np.array((raster_x_flat, raster_y_flat))[:, list(idx)].transpose())[1]
            statusUpdate("Interpolating DFSU to Raster (nearest neighbor)", tic)

            for raster_i, element_i in enumerate(closest_elements):
                for item_i in range(len(dfs_read_data)):
                    if DFSUFieldSummary == "Max":
                        raster_depth_flat[idx[raster_i], item_i] = np.max(dfs_read_data[item_i][:, element_i])
                    elif DFSUFieldSummary == "Last Timestep":
                        raster_depth_flat[idx[raster_i], item_i] = dfs_read_data[item_i][-1, element_i]

            raster_points_with_value = np.where(raster_depth_flat > 0)[0]
            arcpy.AddMessage(np.max(raster_depth_flat))
            idx_remove = ~dfs.geometry.contains(
                np.array((raster_x_flat, raster_y_flat))[:, raster_points_with_value].transpose())
            arcpy.AddMessage(idx_remove)
            if idx_remove.size>0:
                raster_depth_flat[
                np.array([raster_points_with_value[i] for i in [j for j, val in enumerate(idx_remove) if val]])] = 0

            for item_i in range(len(DFSUFields)):
                statusUpdate("Saving Raster", tic)
                raster_depth = raster_depth_flat[:,item_i].reshape(raster_depth.shape[0:2] + tuple([1]))

                raster_depth_compressed = raster_depth
                raster = arcpy.NumPyArrayToRaster(np.flip(raster_depth_compressed[:,:,0],axis=0), lower_left_corner = arcpy.Point(x_limit[0],y_limit[0]),
                                         x_cell_size = raster_cell_size,
                                         y_cell_size = raster_cell_size,
                                         value_to_nodata = 0)
                arcpy.AddMessage(DFSUFile.split("\\")[-1])

                raster_in_memory = os.path.join("in_memory", DFSUFile.split("\\")[-1].replace(".dfsu","_%s %s.tif" % (DFSUFields[item_i],DFSUFieldSummary)))
                raster.save(raster_in_memory)

                arcpy.Clip_management(
                    in_raster=in_memory,
                    rectangle="0 0 0 0",
                    out_raster=os.path.join(RasterOutputFolder, DFSUFile.split("\\")[-1].replace(".dfsu", "_%s %s.tif" % (
                                DFSUFields[item_i], DFSUFieldSummary))),
                    in_template_dataset=r"in_memory\ClipPolygon", nodata_value="-3.402823e+38",
                    clipping_geometry="ClippingGeometry", maintain_clipping_extent="NO_MAINTAIN_EXTENT")


                raster.save(os.path.join(RasterOutputFolder, DFSUFile.split("\\")[-1].replace(".dfsu", "_%s %s.tif" % (
                DFSUFields[item_i], DFSUFieldSummary))))
        return

class DFS2ToRaster(object):
    def __init__(self):
        self.description = "Convert DFS2 to Raster (ArcGIS Pro only)"
        self.label       = "Convert DFS2 to Raster (ArcGIS Pro only)"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        DFS2File = arcpy.Parameter(
            displayName="Input DFS2 File",
            name="DFS2File",
            datatype="File",
            parameterType="Required",
            direction="Input")
        DFS2File.filter.list = ["dfs2"]
        
        DFS2Fields = arcpy.Parameter(
            displayName="DFS2 field to export",
            name="DFS2Fields",
            datatype="String",
            multiValue="true",
            parameterType="Optional",
            direction="Input")
            
        RasterFileOutput = arcpy.Parameter(
            displayName="Output Raster File",
            name="RasterFileOutput",
            datatype="File",
            parameterType="Required",
            direction="Output")
        RasterFileOutput.filter.list = ["tif"]
            
        
        parameters = [DFS2File, DFS2Fields, RasterFileOutput]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        if parameters[0].altered:
            libs = import_or_install(["mikeio"])
            mikeio = libs["mikeio"]
            dfs = mikeio.dfs2.Dfs2(parameters[0].valueAsText)
            parameters[1].filter.list = [item.name for item in dfs.items]
            
        return

    def updateMessages(self, parameters): #optional
        
        return

    def execute(self, parameters, messages):
        DFS2File = parameters[0].valueAsText
        DFS2Fields = parameters[1].valueAsText
        RasterFileOutput = parameters[2].valueAsText
        
        dfs2 = mikeio.dfs2.Dfs2(DFS2File)

        item = dfs2.items[0].name

        data = np.nan_to_num(dfs2.read(items = item).data[0],nan=-999)
        dfs_read = dfs2.read(items=[i for i,item in enumerate(dfs2.items) if item.name in DFS2Fields])


        lower_left_corner = arcpy.PointGeometry(arcpy.Point(dfs2.longitude, dfs2.latitude),"GCS_WGS_1984").projectAs("ETRS_1989_UTM_Zone_32N")[0]
        raster = arcpy.NumPyArrayToRaster(np.flip(data, axis=0), lower_left_corner = lower_left_corner, 
                                             x_cell_size = dfs2.dx,
                                             y_cell_size = dfs2.dy,
                                             value_to_nodata = -999)

        raster.save(RasterFileOutput)
        return
        
class DFSUPlumeStatistics(object):
    def __init__(self):
        self.label       = "Find and analyze volume of plumes from DFSU File"
        self.description = "Find and analyze volume of plumes from Flood Statistics File"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        DFSUFile = arcpy.Parameter(
            displayName="Input DFSU File",
            name="DFSUFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        DFSUFile.filter.list = ["dfsu"]
        
        output_shape_file = arcpy.Parameter(
            displayName="Output shape file",
            name="output_shape_file",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Output")
        
        minimum_water_depth = arcpy.Parameter(
            displayName="Minimum water depth in order ot be included in a plume",
            name="minimum_water_depth",
            datatype="GPDouble",
            parameterType="Required",
            category="Additional Settings",
            direction="Input")
        minimum_water_depth.value = 0.003
        
        parameters = [DFSUFile, output_shape_file, minimum_water_depth]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        
        return

    def updateMessages(self, parameters): #optional

        return

    def execute(self, parameters, messages):
        tic = time.time()
        DFSUFile = parameters[0].valueAsText
        output_shape_file = parameters[1].valueAsText
        minimum_water_depth = float(parameters[2].valueAsText)
        
        dfs = mikeio.dfsu.Dfsu2DH(DFSUFile)
        DFSUField = "Total water depth"

        # element_coordinates = dfs.element_coordinates
                
        dfs_read = dfs.read(items=[i for i,item in enumerate(dfs.items) if item.name in DFSUField])

        dfs_read_data = dfs_read.to_numpy()
        np.nan_to_num(dfs_read_data, copy = False)

        elements_with_water = np.where(dfs_read_data[0,-1,:]>minimum_water_depth)[0]

        element_table = dfs.element_table

        plumes_class = []
        plumes_nodes = []
        plumes_elements = []
        arcpy.SetProgressor("step", "Doing whatever...",
                            0, len(elements_with_water), 1)
        arcpy.AddMessage(len(elements_with_water))
        for element_i, element in enumerate(elements_with_water[:1000]):
            arcpy.SetProgressorPosition(element_i)
            matches_found = []
            for element_node in element_table[element]:
                matches = [i for i,nodes in enumerate(plumes_nodes) if element_node in nodes]
                for match in matches:
                    if match not in matches_found:
                        matches_found.append(match)
            if len(matches_found) > 0:
                plumes_elements[min(matches_found)].add(element)
                for node in element_table[element]:
                    plumes_nodes[min(matches_found)].add(node)
                for match in np.flip(np.sort(matches_found))[:-1]:
                    for node in plumes_nodes[match]:
                        plumes_nodes[min(matches_found)].add(node)
                    for element in plumes_elements[match]:
                        plumes_elements[min(matches_found)].add(element)
                    plumes_elements[min(matches_found)].add(element)
                    del plumes_class[match]
                    del plumes_nodes[match]
                    del plumes_elements[match]
            else:
                plume_class = np.max(plumes_class)+1 if len(plumes_class)>0 else 0
                plumes_class.append(plume_class)
                plumes_nodes.append(set(element_table[element]))
                plumes_elements.append(set([element]))
                
        output_file = arcpy.CreateFeatureclass_management(r"in_memory","boundary", "POLYGON")[0]
        arcpy.AddField_management(output_file, "Class", "LONG")
        arcpy.AddField_management(output_file, "Volume", "FLOAT", field_precision = 15, field_scale = 5)
        arcpy.AddField_management(output_file, "Area", "FLOAT", field_precision = 15, field_scale = 5)


        nodes_coordinates = dfs.node_coordinates

        with arcpy.da.InsertCursor(output_file,["SHAPE@","Class", "Volume"]) as cursor:
            for plume_i in range(len(plumes_class)):
                for element in plumes_elements[plume_i]:
                    node_coordinates = nodes_coordinates[element_table[element],:-1]
                    triangle = arcpy.Polygon(arcpy.Array([arcpy.Point(coords[0],coords[1]) for coords in node_coordinates]))
                    arcpy.AddMessage(dfs_read_data[0, -1, element])
                    cursor.insertRow([triangle, plume_i, dfs_read_data[-1,element]])

        with arcpy.da.UpdateCursor(output_file,["SHAPE@", "Volume", "Area"]) as cursor:
            for row in cursor:
                row[1] = row[1] * row[0].area
                row[2] = row[0].area
                cursor.updateRow(row)
        
        arcpy.Dissolve_management(output_file, output_shape_file , dissolve_field = ["Class"], statistics_fields = [["Volume", "SUM"],["Area","SUM"], ["Volume","MAX"]])
        
        def renameField(shape_file, old_field_name, new_field_name):
            arcpy.AddField_management(output_shape_file, new_field_name, "FLOAT", field_precision = 15, field_scale = 5)
            arcpy.CalculateField_management(output_shape_file, new_field_name, "!%s!" % (old_field_name), "PYTHON_9.3", "")
            arcpy.DeleteField_management(output_shape_file, old_field_name)
        
        field_name_rename_dictionairy = {"SUM_Volume": "Volume", "MAX_Volume": "Max_depth", "SUM_Area": "Area"}
        
        for old_field_name, new_field_name in field_name_rename_dictionairy.items():
            renameField(output_shape_file, old_field_name, new_field_name)
            
        # mxd = arcpy.mapping.MapDocument("CURRENT")
        # df = arcpy.mapping.ListDataFrames(mxd)[0]
        
        # group_name = os.path.splitext(os.path.basename(DFSUFile))[0]
        # empty_group_layer = [layer for layer in arcpy.mapping.ListLayers(mxd, group_name, df) if layer and layer.isGroupLayer is True]
        # if not empty_group_layer:
            # empty_group_mapped = arcpy.mapping.Layer(os.path.dirname(os.path.realpath(__file__)) + r"\Data\EmptyGroup.lyr")
            # empty_group = arcpy.mapping.AddLayer(df, empty_group_mapped, "TOP")
            # empty_group_layer = arcpy.mapping.ListLayers(mxd, "Empty Group", df)[0]
            # empty_group_layer.name = group_name 

        # addLayer = arcpy.mapping.Layer(output_shape_file)
        # arcpy.mapping.AddLayerToGroup(df, empty_group_layer, addLayer, "TOP")
        # updatelayer = [layer for layer in arcpy.mapping.ListLayers(mxd, "", df) if layer.longName == "%s\Plume" % group_name]
        # sourcelayer = arcpy.mapping.Layer(os.path.dirname(os.path.realpath(__file__)) + "\Data\Template_Plume.lyr")
        # arcpy.mapping.UpdateLayer(df,updatelayer,sourcelayer,False)
        # updatelayer.replaceDataSource(unicode(addLayer.workspacePath), 'FILEGDB_WORKSPACE', unicode(output_shape_file.datasetName))
        return
        
class DFSUToPolygons(object):
    def __init__(self):
        self.label       = "Convert DFSU to Polygons"
        self.description = "Convert DFSU to Polygons"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        DFSUFile = arcpy.Parameter(
            displayName="Input DFSU File",
            name="DFSUFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        DFSUFile.filter.list = ["dfsu"]
        
        output_shape_file = arcpy.Parameter(
            displayName="Output shape file",
            name="output_shape_file",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Output")
        
        minimum_water_depth = arcpy.Parameter(
            displayName="Minimum water depth in order ot be included in a plume",
            name="minimum_water_depth",
            datatype="GPDouble",
            parameterType="Required",
            category="Additional Settings",
            direction="Input")
        minimum_water_depth.value = 0.003
        
        parameters = [DFSUFile, output_shape_file, minimum_water_depth]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        
        return

    def updateMessages(self, parameters): #optional
        
        return

    def execute(self, parameters, messages):
        tic = time.time()
        DFSUFile = parameters[0].valueAsText
        output_shape_file = parameters[1].valueAsText
        minimum_water_depth = float(parameters[2].valueAsText)
        
        statusUpdate("Reading DFSU-file",tic)
        dfs = mikeio.dfsu.Dfsu2DH(DFSUFile)
        DFSUField = "Total water depth"

        element_coordinates = dfs.geometry.element_coordinates
                
        dfs_read = dfs.read(items=[i for i,item in enumerate(dfs.items) if item.name in DFSUField])

        dfs_read_data = np.nan_to_num(dfs_read.to_numpy(), copy = False)
        
        statusUpdate("Finding wet elements",tic)
        elements_with_water = np.where(dfs_read_data[0,-1,:]>minimum_water_depth)[0]
        
        statusUpdate("Retrieving element table",tic)
        element_table = dfs.element_table
        
        statusUpdate("Creating polygon class",tic)
        output_file = arcpy.CreateFeatureclass_management(r"in_memory","boundary", "POLYGON")[0]
        arcpy.AddField_management(output_file, "Depth", "FLOAT", field_precision = 15, field_scale = 5)

        statusUpdate("Retrieving node coordinates",tic)
        nodes_coordinates = dfs.node_coordinates
        
        arcpy.SetProgressor("step", "Inserting wet polygons into feature class...",
                    0, len(elements_with_water), 1)
        with arcpy.da.InsertCursor(output_file,["SHAPE@", "Depth"]) as cursor:
            for element_i, element in enumerate(elements_with_water):
                    node_coordinates = nodes_coordinates[element_table[element],:-1]
                    triangle = arcpy.Polygon(arcpy.Array([arcpy.Point(coords[0],coords[1]) for coords in node_coordinates]))
                    cursor.insertRow([triangle, dfs_read_data[0,-1,element]])
                    arcpy.SetProgressorPosition(element_i)
        arcpy.CopyFeatures_management(output_file, output_shape_file)
        return
        
class CutFromMesh(object):
    def __init__(self):
        self.label       = "Remove Elements from Mesh based on shapefile"
        self.description = "Remove Elements from Mesh based on shapefile"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        MeshFile = arcpy.Parameter(
            displayName="Input Mesh File",
            name="MeshFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        MeshFile.filter.list = ["mesh"]
        
        crop_shapefile = arcpy.Parameter(
            displayName="Input Shapefile (crop elements that overlap shapefile)",
            name="crop_shapefile",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input")
        
        MeshFileOutput = arcpy.Parameter(
            displayName="Output Mesh File with elements removed",
            name="MeshFileOutput",
            datatype="File",
            parameterType="Required",
            direction="Output")
        MeshFileOutput.filter.list = ["mesh"]
        
        parameters = [MeshFile, crop_shapefile, MeshFileOutput]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        if parameters[0].ValueAsText and not parameters[2].ValueAsText:
            parameters[2].value = parameters[0].ValueAsText.replace(".mesh","_cropped.mesh")
        return

    def updateMessages(self, parameters): #optional
        
        return

    def execute(self, parameters, messages):
        tic = time.time()
        MeshFile = parameters[0].valueAsText
        crop_shapefile = parameters[1].valueAsText
        MeshFileOutput = parameters[2].valueAsText
                
        try:
            arcpy.management.Delete("in_memory\Points")
            arcpy.management.Delete("in_memory\crop_dissolved")
        except Exception as e:
            pass

        mesh = mikeio.dfsu.Mesh(MeshFile)
        crop_dissolved = arcpy.Dissolve_management(crop_shapefile, "in_memory\crop_dissolved", multi_part = "MULTI_PART")[0]
            
        element_coordinates = mesh.element_coordinates[:,0:2]

        points_filepath = arcpy.CreateFeatureclass_management("in_memory", "Points", "POINT")[0]
        with arcpy.da.InsertCursor(points_filepath, "SHAPE@") as cursor:
            for point_shape in [arcpy.Point(element[0], element[1]) for element in element_coordinates]:
                cursor.insertRow([point_shape])
                
        points_within = arcpy.management.SelectLayerByLocation(points_filepath, overlap_type = "WITHIN", select_features = crop_dissolved, invert_spatial_relationship = "INVERT")[0]
        element_IDs = [ID-1 for ID in list(points_within.getSelectionSet())]

        mesh.write(MeshFileOutput, elements = element_IDs)
        
        return
        
class CutFromDFSU(object):
    def __init__(self):
        self.label       = "Remove Elements from DFSU based on shapefile"
        self.description = "Remove Elements from DFSU based on shapefile"
        self.canRunInBackground = True

    def getParameterInfo(self):
        #Define parameter definitions

        # Input Features parameter
        MeshFile = arcpy.Parameter(
            displayName="Input DFSU File",
            name="MeshFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        MeshFile.filter.list = ["DFSU"]
        
        crop_shapefile = arcpy.Parameter(
            displayName="Input Shapefile (crop elements that overlap shapefile)",
            name="crop_shapefile",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input")
        
        MeshFileOutput = arcpy.Parameter(
            displayName="Output DFSU File with elements removed",
            name="MeshFileOutput",
            datatype="File",
            parameterType="Required",
            direction="Output")
        MeshFileOutput.filter.list = ["DFSU"]
        
        parameters = [MeshFile, crop_shapefile, MeshFileOutput]
        
        return parameters

    def isLicensed(self): #optional
        return True

    def updateParameters(self, parameters): #optional
        if parameters[0].ValueAsText and not parameters[2].ValueAsText:
            parameters[2].value = os.path.join(os.path.dirname(parameters[0].ValueAsText), "TIN")
        return

    def updateMessages(self, parameters): #optional
        
        return

    def execute(self, parameters, messages):
        tic = time.time()
        MeshFile = parameters[0].valueAsText
        crop_shapefile = parameters[1].valueAsText
        MeshFileOutput = parameters[2].valueAsText
                
        try:
            arcpy.management.Delete("in_memory\Points")
            arcpy.management.Delete("in_memory\crop_dissolved")
        except Exception as e:
            pass

        mesh = mikeio.dfsu.Dfsu(MeshFile)
        crop_dissolved = arcpy.Dissolve_management(crop_shapefile, "in_memory\crop_dissolved", multi_part = "MULTI_PART")[0]
            
        element_coordinates = mesh.element_coordinates[:,0:2]

        points_filepath = arcpy.CreateFeatureclass_management("in_memory", "Points", "POINT")[0]
        with arcpy.da.InsertCursor(points_filepath, "SHAPE@") as cursor:
            for point_shape in [arcpy.Point(element[0], element[1]) for element in element_coordinates]:
                cursor.insertRow([point_shape])
                
        points_within = arcpy.management.SelectLayerByLocation(points_filepath, overlap_type = "WITHIN", select_features = crop_dissolved)[0]
        element_IDs = [ID-1 for ID in list(points_within.getSelectionSet())]

        mesh.write(MeshFileOutput, data = mesh.read(elements = element_IDs), items = mesh.items, elements = element_IDs)
        
        return

# if __name__ == '__main__':
#     DHMFile = r"\\files\Projects\RWA2022N001XX\RWA2022N00174\Model\04_DTM\Viborg_Viborg (3).tif"
#     MeshFile = "C:\Offline\VOR_Status\Mesh\Mesh_v1.1.mesh"
#     MeshFileOutput = MeshFile.replace(".mesh","_test.mesh")
#
#     # statusUpdate("Reading Mesh", tic)
#     dfs = mikeio.dfsu.Mesh(MeshFile)
#
#     # statusUpdate("Reading Mesh: Getting Node Coordinates", tic)
#     data = dfs.node_coordinates
#     node_codes = dfs.codes
#
#     # statusUpdate("Reading Raster", tic)
#     DHMRaster = np.flip(arcpy.RasterToNumPyArray(DHMFile, nodata_to_value=0), axis=0)
#
#     DHMRasterInfo = np.array([float(arcpy.GetRasterProperties_management(DHMFile, "LEFT")[0].replace(",", ".")),
#                               float(arcpy.GetRasterProperties_management(DHMFile, "BOTTOM")[0].replace(",", ".")),
#                               float(arcpy.GetRasterProperties_management(DHMFile, "CELLSIZEX")[0].replace(",", ".")),
#                               float(arcpy.GetRasterProperties_management(DHMFile, "CELLSIZEY")[0].replace(",", "."))])
#     DHMRasterXs = np.arange(DHMRasterInfo[0], DHMRasterInfo[0] + DHMRaster.shape[1] * DHMRasterInfo[2],
#                             float(DHMRasterInfo[2])).astype(np.float32)
#     DHMRasterYs = np.arange(DHMRasterInfo[1], DHMRasterInfo[1] + DHMRaster.shape[0] * DHMRasterInfo[3],
#                             float(DHMRasterInfo[3])).astype(np.float32)
#
#     DHMRasterX, DHMRasterY = np.meshgrid(DHMRasterXs, DHMRasterYs)
#     DHMRasterXsFlat = DHMRasterX.flatten()
#     DHMRasterYsFlat = DHMRasterY.flatten()
#     DHMRasterFlat = DHMRaster.flatten()
#
#     idx = np.where(DHMRasterFlat != 0)
#     DHMRasterXsFlatSparse = DHMRasterXsFlat[idx]
#     DHMRasterYsFlatSparse = DHMRasterYsFlat[idx]
#     DHMRasterFlatSparse = DHMRasterFlat[idx]
#
#     tic = time.time()
#     bedLevelFlat = np.zeros((data.shape[0]), dtype=np.float64)
#
#     # statusUpdate("Interpolating raster to mesh (nearest neighbor)", tic)
#     for row in range(int(len(bedLevelFlat))):
#         bedLevelFlat[row] = DHMRaster[
#             bisect.bisect_left(DHMRasterYs, data[row, 1]), bisect.bisect_left(DHMRasterXs, data[row, 0])]
#
#     # statusUpdate("Saving mesh", tic)
#     dfs.zn = bedLevelFlat
#     dfs.write(MeshFileOutput)

class MeshToTIN(object):
    def __init__(self):
        self.label = "Convert Mesh to TIN (ArcGIS Pro only)"
        self.description = "Convert Mesh to TIN (ArcGIS Pro only)"
        self.canRunInBackground = True

    def getParameterInfo(self):
        # Define parameter definitions

        # Input Features parameter
        MeshFile = arcpy.Parameter(
            displayName="Input Mesh File",
            name="MeshFile",
            datatype="File",
            parameterType="Required",
            direction="Input")
        MeshFile.filter.list = ["mesh"]

        TIN = arcpy.Parameter(
            displayName="Output TIN",
            name="TIN",
            datatype="DETin",
            parameterType="Required",
            direction="Output")

        clip_TIN = arcpy.Parameter(
            displayName="Clip TIN to boundary polylines?",
            name="clip_TIN",
            datatype="Boolean",
            parameterType="optional",
            direction="Input")

        parameters = [MeshFile, TIN, clip_TIN]

        return parameters

    def isLicensed(self):  # optional
        return True

    import os

    def updateParameters(self, parameters):
        p0, p1 = parameters[0], parameters[1]

        # strip quotes the user/Catalog may have added
        for p in (p0, p1):
            if p.altered and p.valueAsText:
                cleaned = p.valueAsText.replace('"', '').replace("'", "")
                if cleaned != p.valueAsText:
                    p.value = cleaned

        # auto-fill p1 from p0, unless the user has typed something in p1 themselves
        if p0.altered and not p1.altered and p0.valueAsText:
            first = p0.valueAsText.split(";")[0]  # only the first path
            p1.value = os.path.splitext(first)[0]  # strips only the extension
        return

    def updateMessages(self, parameters):  # optional
        return

    def execute(self, parameters, messages):
        arcpy.SetProgressorLabel("Loading Mesh File")
        mesh_file = parameters[0].ValueAsText
        TIN = parameters[1].ValueAsText
        arcpy.AddMessage(TIN)
        clip_TIN = parameters[2].Value
        libs = import_or_install(["mikeio"])
        mikeio = libs["mikeio"]
        dfs = mikeio.dfsu.Mesh(mesh_file)
        arcpy.SetProgressorLabel("Reading Mesh File Element Coordinates")
        node_coordinates = dfs.node_coordinates

        sr = dfs.geometry.projection_string
        arcpy.SetProgressorLabel("Creating Feature Class")
        arcpy.CreateFeatureclass_management("in_memory", "nodes_Z", "POINT", has_z="Enabled", spatial_reference=sr)
        # arcpy.AddField_management(os.path.join(nodesPath, nodesName), "Z", "DOUBLE")

        arcpy.SetProgressorLabel("Adding each element to the feature class")
        with arcpy.da.InsertCursor(os.path.join("in_memory", "nodes_Z"), ["SHAPE@"]) as cursor:
            for node in node_coordinates:
                cursor.insertRow([arcpy.Point(node[0], node[1], node[2])])

        if arcpy.CheckExtension("3D") == "Available":
            arcpy.CheckOutExtension("3D")
        else:
            raise RuntimeError("3D Analyst extension is not available")

        if clip_TIN:
            print("Preparing clip")
            arcpy.CreateFeatureclass_management("in_memory", "ClipPolygon", "POLYGON", spatial_reference=sr)
            boundary_xy_table = dfs.geometry.boundary_polylines.lines[0].xy
            polygons = arcpy.Polygon(arcpy.Array([arcpy.Point(xy[0], xy[1]) for xy in boundary_xy_table]))
            with arcpy.da.InsertCursor("in_memory\ClipPolygon", "SHAPE@") as cursor:
                cursor.insertRow([polygons])



            if len(dfs.geometry.boundary_polylines.lines) > 3:
                arcpy.CreateFeatureclass_management("in_memory", "CutPolygon", "POLYGON", spatial_reference=sr)
                cut_polygons = dfs.geometry.boundary_polylines.lines[1:]
                # arcpy.AddMessage(dfs.geometry.boundary_polylines.lines)
                polygons = []
                # arcpy.AddMessage(cut_polygons)
                for cut_polygon in cut_polygons:
                    boundary_xy_table = cut_polygon.xy
                    polygons.append(arcpy.Polygon(arcpy.Array([arcpy.Point(xy[0], xy[1]) for xy in boundary_xy_table])))
                with arcpy.da.InsertCursor("in_memory\CutPolygon", "SHAPE@") as cursor:
                    for polygon in polygons:
                        cursor.insertRow([polygon])

                print("Creating TIN")
                arcpy.ddd.CreateTin(TIN, dfs.geometry.projection_string,
                                    r"in_memory\nodes_Z Shape.Z Mass_Points; in_memory\ClipPolygon <None> Hard_Clip; in_memory\CutPolygon <None> Hard_Erase")
            else:
                arcpy.AddMessage("Continuing without Cut polygon")
                arcpy.AddMessage(dfs.geometry.projection_string)
                arcpy.AddMessage(arcpy.Describe(r"in_memory\ClipPolygon").spatialReference.name)
                arcpy.AddMessage(arcpy.Describe(r"in_memory\nodes_Z").spatialReference.name)

                arcpy.ddd.CreateTin(
                    TIN,
                    dfs.geometry.projection_string,
                    r"in_memory\nodes_Z Shape.Z Mass_Points; in_memory\ClipPolygon <None> Hard_Clip"
                )
        else:
            arcpy.AddMessage(dfs.geometry.projection_string)

            arcpy.ddd.CreateTin(TIN, dfs.geometry.projection_string,
                                r"in_memory\nodes_Z Shape.Z Mass_Points")
        return

# if __name__ == "__main__":
#     # DHMFile = r"C:\Users\ELNN\OneDrive - Ramboll\Documents\Aarhus Vand\Vesterbro Torv\MIKE_URBAN\04_DTM\DTM_Status.tif"
#     DHMFile = r"C:\Users\ELNN\OneDrive - Ramboll\Documents\Aarhus Vand\Vesterbro Torv\MIKE_URBAN\04_DTM\Løsningsforslag 2023-12-18.tif"
#     mesh_files = [
#                     r"C:\Users\ELNN\OneDrive - Ramboll\Documents\Aarhus Vand\Vesterbro Torv\MIKE_URBAN\07_MESH\VBT_Mesh_2023_11_29.mesh"
#                 ]
#     mesh_files = np.flip(mesh_files)
#     for MeshFile in mesh_files:
#         print(MeshFile)
#
#         MeshFileOutput = os.path.join(r"C:\Users\ELNN\OneDrive - Ramboll\Documents\Aarhus Vand\Vesterbro Torv\MIKE_URBAN\07_MESH\Nødoverløb med jordbassiner", os.path.basename(MeshFile).replace(".mesh", "_interp.mesh"))
#
#         dfs = mikeio.dfsu.Mesh(MeshFile)
#
#         data = dfs.node_coordinates
#
#         DHMRaster = np.flip(arcpy.RasterToNumPyArray(DHMFile, nodata_to_value=0), axis=0)
#
#         DHMRasterInfo = np.array([float(arcpy.GetRasterProperties_management(DHMFile, "LEFT")[0].replace(",", ".")),
#                                   float(arcpy.GetRasterProperties_management(DHMFile, "BOTTOM")[0].replace(",", ".")),
#                                   float(arcpy.GetRasterProperties_management(DHMFile, "CELLSIZEX")[0].replace(",", ".")),
#                                   float(arcpy.GetRasterProperties_management(DHMFile, "CELLSIZEY")[0].replace(",", "."))])
#
#         raster = arcpy.Raster(DHMFile)
#         lower_left_corner = arcpy.Point(raster.extent.XMin, raster.extent.YMin)
#         DHMRasterXs = lower_left_corner.X + np.arange(raster.width) * raster.meanCellWidth + raster.meanCellWidth/2
#         DHMRasterYs = lower_left_corner.Y + np.arange(raster.height) * raster.meanCellHeight + raster.meanCellHeight/2
#
#         # DHMRasterXs = np.arange(DHMRasterInfo[0],DHMRasterInfo[0]+DHMRaster.shape[1]*DHMRasterInfo[2],float(DHMRasterInfo[2])).astype(np.float32)
#         # DHMRasterYs = np.arange(DHMRasterInfo[1],DHMRasterInfo[1]+DHMRaster.shape[0]*DHMRasterInfo[3],float(DHMRasterInfo[3])).astype(np.float32 )
#
#         interp = RegularGridInterpolator((DHMRasterYs, DHMRasterXs),
#                                          DHMRaster)
#
#         # DHMRasterX, DHMRasterY = np.meshgrid(DHMRasterXs,DHMRasterYs)
#         # DHMRasterXsFlat = DHMRasterX.flatten()
#         # DHMRasterYsFlat = DHMRasterY.flatten()
#         # DHMRasterFlat = DHMRaster.flatten()
#
#         # idx = np.where(DHMRasterFlat!=0)
#         # DHMRasterXsFlatSparse = DHMRasterXsFlat[idx]
#         # DHMRasterYsFlatSparse = DHMRasterYsFlat[idx]
#         # DHMRasterFlatSparse = DHMRasterFlat[idx]
#
#         tic = time.time()
#         bedLevelFlat = np.zeros((data.shape[0]), dtype=np.float64)
#
#         bedLevelFlat = interp(data[:, [1, 0]])
#         # for row in range(int(len(bedLevelFlat))):
#         #     try:
#         #         bedLevelFlat[row] = interp([bisect.bisect_left(DHMRasterYs, data[row,1]),bisect.bisect_left(DHMRasterXs, data[row,0])]
#         #     except Exception as e:
#         #         bedLevelFlat[row] = 0
#
#         dfs.zn = bedLevelFlat
#         dfs.write(MeshFileOutput)


# ======================================================================
# NOTE: Keep your existing imports at the top of the file unchanged
# (arcpy, os, numpy as np, matplotlib.pyplot as plt, Slider, Button,
# FuncAnimation, cKDTree, import_or_install, ...).
# The only additions needed are these standard-library imports:
# ======================================================================
import datetime
import math
import re


# ======================================================================
# Interactive plot extension (self-contained, no new dependencies)
# ======================================================================

class InteractivePlotTools(object):
    """
    Adds interactive behaviour to an existing Matplotlib figure.

    Usage (after all plots and legends have been created):

        InteractivePlotTools.attach_line_data(line, x=..., y=..., label=...)
        InteractivePlotTools(fig, log=arcpy.AddMessage).install()

    Only lines that have data attached with attach_line_data() are
    interactive. All other artists are left untouched.
    """

    SHORTCUTS = [
        ("Click plotted line", "Highlight line and display selected point value"),
        ("ESC", "Clear selection and restore all lines"),
        ("E", "Toggle all legends"),
        ("Shift + E", "Display maximum Y-value in legend"),
        ("C", "Copy selected series data to clipboard"),
        ("T", "Change figure dimensions"),
        ("D", "Insert horizontal reference line"),
        ("Click legend text", "Rename legend entry"),
    ]

    # --------------------------------------------------
    # Construction / registration
    # --------------------------------------------------

    def __init__(
            self,
            fig,
            log=None,
            relayout=None,
            decimal=".",
            pick_radius=6,
            dim_factor=0.25
    ):
        """
        fig         : Matplotlib figure to extend
        log         : callable(str) used for messages (e.g. arcpy.AddMessage)
        relayout    : optional callable run after a resize (e.g. fig.tight_layout)
        decimal     : decimal separator used when copying to the clipboard.
                      Use "," if your Excel uses a comma as decimal separator.
        pick_radius : pick tolerance in points
        dim_factor  : alpha multiplier for non-selected lines
        """
        self.fig = fig
        self._log = log or print
        self._relayout = relayout
        self.decimal = decimal
        self.pick_radius = pick_radius
        self.dim_factor = dim_factor

        self.lines = []              # interactive Line2D objects
        self.axes = []               # axes that contain interactive lines
        self._orig = {}              # line -> original appearance
        self._names = {}             # line -> displayed series name
        self._legend_texts = {}      # legend Text -> line
        self._max_in_legend = False

        self.active_ax = None
        self.selected_line = None
        self.selected_index = None

        self._annotation = None
        self._vlines = []
        self._hlines = []
        self._toast = None
        self._toast_timer = None
        self._pick_state = (None, float("inf"))
        self._cids = []

        # Keep a strong reference: Matplotlib only holds weak references
        # to bound-method callbacks.
        fig._interactive_plot_tools = self

    @staticmethod
    def attach_line_data(
            line,
            x,
            y=None,
            label=None,
            y_for_max=None,
            pick_radius=6
    ):
        """
        Attach the original data and series label to a plotted line and make
        it pickable.

        y=None means "read the live data from the line" (used for animated
        lines whose ydata changes). y_for_max optionally supplies the data
        used for the 'maximum' legend entry (e.g. all time steps).
        """
        if label is None:
            label = line.get_label()

        line.interactive_data = {
            "x": x,
            "y": y,
            "label": label,
            "y_for_max": y_for_max
        }
        line.set_picker(float(pick_radius))
        return line

    def install(self):
        self._register_lines()
        self._register_legends()
        self._free_default_keys()

        canvas = self.fig.canvas
        self._cids = [
            canvas.mpl_connect("pick_event", self._on_pick),
            canvas.mpl_connect("key_press_event", self._on_key),
            canvas.mpl_connect("motion_notify_event", self._on_motion),
        ]

        self._print_shortcuts()
        return self

    def disconnect(self):
        for cid in self._cids:
            self.fig.canvas.mpl_disconnect(cid)
        self._cids = []

    def _register_lines(self):
        for ax in self.fig.axes:
            for line in ax.get_lines():
                data = getattr(line, "interactive_data", None)

                if not data:
                    continue

                self.lines.append(line)

                if ax not in self.axes:
                    self.axes.append(ax)

                self._orig[line] = {
                    "lw": line.get_linewidth(),
                    "alpha": line.get_alpha(),
                    "z": line.get_zorder()
                }
                self._names[line] = data.get("label") or line.get_label()

    def _register_legends(self):
        """Map every legend Text to its plotted line and make it clickable."""
        by_label = {}
        for line in self.lines:
            by_label[line.get_label()] = line
            by_label[self._names[line]] = line

        for ax in self.fig.axes:
            legend = ax.get_legend()

            if legend is None:
                continue

            texts = legend.get_texts()
            handles, _ = ax.get_legend_handles_labels()

            for i, text in enumerate(texts):
                line = None

                if len(handles) == len(texts) and handles[i] in self._orig:
                    line = handles[i]
                else:
                    line = by_label.get(text.get_text())

                if line is None:
                    continue

                text.set_picker(True)
                self._legend_texts[text] = line

    @staticmethod
    def _free_default_keys():
        """
        'c' is bound to 'back' in Matplotlib's default keymap. Remove it so
        that pressing C only copies data.
        """
        try:
            import matplotlib as mpl

            keys = list(mpl.rcParams["keymap.back"])

            if "c" in keys:
                keys.remove("c")
                mpl.rcParams["keymap.back"] = keys
        except Exception:
            pass

    def _print_shortcuts(self):
        self._say("Interactive plot shortcuts:")

        for key, action in self.SHORTCUTS:
            self._say("  {:<18} {}".format(key, action))

        self._say(
            "  (Caps Lock swaps E and Shift + E)"
        )

    # --------------------------------------------------
    # Helpers: messages, dialogs, clipboard
    # --------------------------------------------------

    def _say(self, message):
        try:
            self._log(message)
        except Exception:
            pass

    def _notify(self, message, error=False):
        """Log a message and show a short-lived note on the figure."""
        self._say(("WARNING: " if error else "") + message)

        try:
            self._clear_toast(redraw=False)

            self._toast = self.fig.text(
                0.01,
                0.005,
                message,
                fontsize=7,
                color="firebrick" if error else "0.2",
                va="bottom",
                ha="left",
                bbox=dict(
                    boxstyle="round,pad=0.25",
                    fc="lightyellow",
                    ec="0.6",
                    alpha=0.95
                ),
                zorder=100
            )

            timer = self.fig.canvas.new_timer(interval=3500)
            timer.single_shot = True
            timer.add_callback(self._clear_toast)
            timer.start()
            self._toast_timer = timer

            self.fig.canvas.draw_idle()
        except Exception:
            pass

    def _clear_toast(self, redraw=True):
        if self._toast_timer is not None:
            try:
                self._toast_timer.stop()
            except Exception:
                pass
            self._toast_timer = None

        if self._toast is not None:
            try:
                self._toast.remove()
            except Exception:
                pass
            self._toast = None

            if redraw:
                self.fig.canvas.draw_idle()

    def _canvas_kind(self):
        module = type(self.fig.canvas).__module__.lower()

        if "qt" in module:
            return "qt"

        if "tk" in module:
            return "tk"

        return "other"

    def _tk_root(self):
        """Return (root, owns_root) for Tk dialogs / clipboard."""
        import tkinter as tk

        if self._canvas_kind() == "tk":
            window = getattr(self.fig.canvas.manager, "window", None)

            if window is not None:
                return window, False

        root = tk.Tk()
        root.withdraw()

        try:
            root.attributes("-topmost", True)
        except Exception:
            pass

        return root, True

    def _ask_string(self, title, prompt, initial=""):
        """Modal text input. Returns the string, or None if cancelled."""
        kind = self._canvas_kind()

        try:
            if kind == "qt":
                from matplotlib.backends.qt_compat import QtWidgets

                text, ok = QtWidgets.QInputDialog.getText(
                    self.fig.canvas,
                    title,
                    prompt,
                    text=initial
                )

                return text if ok else None

            from tkinter import simpledialog

            root, owns = self._tk_root()

            try:
                return simpledialog.askstring(
                    title,
                    prompt,
                    initialvalue=initial,
                    parent=root
                )
            finally:
                if owns:
                    root.destroy()

        except Exception as exc:
            self._notify(
                "Could not open input dialog: {}".format(exc),
                error=True
            )
            return None

    def _ask_float(self, title, prompt, initial=""):
        """Ask for a number; re-prompts on invalid input, None on cancel."""
        message = prompt

        while True:
            answer = self._ask_string(title, message, initial)

            if answer is None:
                return None

            text = answer.strip().replace(",", ".")

            try:
                value = float(text)

                if not math.isfinite(value):
                    raise ValueError

                return value
            except ValueError:
                initial = answer
                message = "'{}' is not a valid number.\n{}".format(
                    answer.strip(),
                    prompt
                )

    def _copy_to_clipboard(self, text):
        kind = self._canvas_kind()

        if kind == "qt":
            from matplotlib.backends.qt_compat import QtWidgets

            QtWidgets.QApplication.clipboard().setText(text)
            return

        root, owns = self._tk_root()

        try:
            root.clipboard_clear()
            root.clipboard_append(text)
            root.update()
        finally:
            if owns:
                root.destroy()

    # --------------------------------------------------
    # Helpers: data access and formatting
    # --------------------------------------------------

    def _line_series(self, line):
        """Return (x, y) arrays for a line (live y if none was attached)."""
        data = line.interactive_data

        x = data["x"]
        y = data["y"]

        if x is None:
            x = line.get_xdata(orig=True)

        if y is None:
            y = line.get_ydata(orig=True)

        return np.asarray(x), np.asarray(y, dtype=float)

    def _line_max(self, line):
        data = line.interactive_data

        source = data.get("y_for_max")

        if source is None:
            source = self._line_series(line)[1]

        try:
            array = np.asarray(source, dtype=float)

            if array.size == 0 or not np.isfinite(array).any():
                return None

            return float(np.nanmax(array))
        except Exception:
            return None

    def _fmt_num(self, value, compact=False, decimal="."):
        try:
            value = float(value)
        except (TypeError, ValueError):
            return ""

        if not math.isfinite(value):
            return ""

        text = "{:.2f}".format(value) if compact else repr(value)

        if decimal != ".":
            text = text.replace(".", decimal)

        return text

    @staticmethod
    def _as_datetime64(x):
        if x.dtype.kind == "M":
            return x

        if (
                x.dtype.kind == "O"
                and x.size
                and isinstance(x.flat[0], datetime.datetime)
        ):
            try:
                return np.array(
                    [
                        np.datetime64(v.replace(tzinfo=None), "us")
                        for v in x
                    ],
                    dtype="datetime64[us]"
                )
            except Exception:
                return None

        return None

    def _format_x(self, x, compact=False, decimal="."):
        """Format X-values; timestamps are rounded to whole seconds."""
        x = np.asarray(x)
        times = self._as_datetime64(x)

        if times is not None:
            rounded = (
                    times.astype("datetime64[ms]")
                    + np.timedelta64(500, "ms")
            ).astype("datetime64[s]")

            strings = np.datetime_as_string(rounded, unit="s")

            return [
                "" if s == "NaT" else str(s).replace("T", " ")
                for s in strings
            ]

        try:
            return [
                self._fmt_num(v, compact, decimal)
                for v in x.astype(float)
            ]
        except (TypeError, ValueError):
            return [str(v) for v in x]

    @staticmethod
    def _clean_cell(text):
        return re.sub(r"[\t\r\n]+", " ", str(text)).strip()

    def _toolbar_active(self):
        toolbar = getattr(self.fig.canvas, "toolbar", None)

        if toolbar is None:
            return False

        return str(getattr(toolbar, "mode", "")) != ""

    # --------------------------------------------------
    # Event handlers
    # --------------------------------------------------

    def _on_motion(self, event):
        if event.inaxes is not None and event.inaxes in self.axes:
            self.active_ax = event.inaxes

    def _on_pick(self, event):
        try:
            mouse = event.mouseevent

            if mouse.button != 1 or self._toolbar_active():
                return

            artist = event.artist

            if artist in self._legend_texts:
                self.rename_legend_entry(artist)

            elif artist in self._orig:
                self._pick_line(artist, mouse)

        except Exception as exc:
            self._notify("Selection failed: {}".format(exc), error=True)

    def _on_key(self, event):
        key = event.key

        if not key:
            return

        try:
            if key == "escape":
                self.clear_selection()

            elif key == "E":
                self.toggle_legend_max()

            elif key == "e":
                self.toggle_legends()

            elif key.lower() == "c":
                self.copy_selected()

            elif key.lower() == "t":
                self.change_figure_size()

            elif key.lower() == "d":
                self.add_horizontal_line(event)

        except Exception as exc:
            self._notify(
                "Action '{}' failed: {}".format(key, exc),
                error=True
            )

    # --------------------------------------------------
    # 1 + 2. Selection, highlight, annotation, vertical line
    # --------------------------------------------------

    def _nearest_point(self, line, mouse):
        xy = np.ma.filled(line.get_xydata(), np.nan)

        if xy is None or len(xy) == 0:
            return None, float("inf")

        points = line.get_transform().transform(
            np.asarray(xy, dtype=float)
        )

        distance = np.hypot(
            points[:, 0] - mouse.x,
            points[:, 1] - mouse.y
        )

        if not np.isfinite(distance).any():
            return None, float("inf")

        index = int(np.nanargmin(distance))

        return index, float(distance[index])

    def _pick_line(self, line, mouse):
        index, distance = self._nearest_point(line, mouse)

        if index is None:
            return

        # One click can pick several overlapping lines. Keep the closest.
        last_mouse, last_distance = self._pick_state

        if last_mouse is mouse and distance >= last_distance:
            return

        self._pick_state = (mouse, distance)
        self.select(line, index)

    def select(self, line, index):
        self.selected_line = line
        self.selected_index = index

        self._apply_highlight()
        self._update_annotation()
        self._update_vlines()

        self.fig.canvas.draw_idle()

    def clear_selection(self):
        self.selected_line = None
        self.selected_index = None
        self._pick_state = (None, float("inf"))

        self._apply_highlight()
        self._remove_annotation()
        self._remove_vlines()

        self.fig.canvas.draw_idle()

    def refresh(self):
        """
        Re-position the annotation after live line data changed
        (e.g. animation frame). Does not trigger a redraw.
        """
        line = self.selected_line

        if line is None or line.interactive_data["y"] is not None:
            return

        self._update_annotation()

    def _apply_highlight(self):
        for line in self.lines:
            original = self._orig[line]
            base_alpha = 1.0 if original["alpha"] is None else original["alpha"]

            if self.selected_line is None:
                line.set_linewidth(original["lw"])
                line.set_alpha(original["alpha"])
                line.set_zorder(original["z"])

            elif line is self.selected_line:
                line.set_linewidth(original["lw"] * 2.0 + 0.5)
                line.set_alpha(1.0)
                line.set_zorder(original["z"] + 5)

            else:
                line.set_linewidth(original["lw"])
                line.set_alpha(base_alpha * self.dim_factor)
                line.set_zorder(original["z"])

    def _selected_point(self):
        """Return (x_numeric, x_original, y) for the selected point."""
        line = self.selected_line
        index = self.selected_index

        if line is None or index is None:
            return None

        xy = np.ma.filled(line.get_xydata(), np.nan)
        x, y = self._line_series(line)

        if index >= len(xy) or index >= len(y) or index >= len(x):
            return None

        if not np.isfinite(y[index]) or not np.isfinite(xy[index, 0]):
            return None

        return float(xy[index, 0]), x[index], float(y[index])

    def _remove_annotation(self):
        if self._annotation is not None:
            try:
                self._annotation.remove()
            except (ValueError, NotImplementedError, AttributeError):
                pass

            self._annotation = None

    def _update_annotation(self):
        self._remove_annotation()

        point = self._selected_point()

        if point is None:
            return

        line = self.selected_line
        ax = line.axes
        x_numeric, x_original, y_value = point

        x_text = self._format_x(
            np.asarray([x_original]),
            compact=True
        )[0]

        text = "{}\n{}: {}\n{}: {}".format(
            self._names[line],
            ax.get_xlabel() or "x",
            x_text,
            ax.get_ylabel() or "y",
            self._fmt_num(y_value, compact=True)
        )

        # Place the box on the side with the most room
        try:
            fraction = ax.transAxes.inverted().transform(
                ax.transData.transform((x_numeric, y_value))
            )
        except Exception:
            fraction = (0.0, 0.0)

        right = fraction[0] > 0.6
        top = fraction[1] > 0.8

        self._annotation = ax.annotate(
            text,
            xy=(x_numeric, y_value),
            xytext=(-12 if right else 12, -14 if top else 14),
            textcoords="offset points",
            ha="right" if right else "left",
            va="top" if top else "bottom",
            fontsize=7,
            bbox=dict(
                boxstyle="round,pad=0.3",
                fc="white",
                ec="0.4",
                alpha=0.9
            ),
            arrowprops=dict(
                arrowstyle="-",
                color="0.4",
                linewidth=0.8
            ),
            annotation_clip=False,
            zorder=10
        )

    def _remove_vlines(self):
        for vline in self._vlines:
            try:
                vline.remove()
            except (ValueError, NotImplementedError, AttributeError):
                pass

        self._vlines = []

    def _update_vlines(self):
        self._remove_vlines()

        point = self._selected_point()

        if point is None:
            return

        for ax in self.axes:
            self._vlines.append(
                ax.axvline(
                    point[0],
                    color="0.35",
                    linestyle="--",
                    linewidth=0.8,
                    alpha=0.6,
                    zorder=1
                )
            )

    # --------------------------------------------------
    # 3. Legends
    # --------------------------------------------------

    def _legends(self):
        legends = []

        for ax in self.fig.axes:
            legend = ax.get_legend()

            if legend is not None:
                legends.append(legend)

        legends.extend(self.fig.legends)

        return legends

    def _legend_label(self, line):
        name = self._names[line]

        if self._max_in_legend:
            maximum = self._line_max(line)

            if maximum is not None:
                return "{} (max: {})".format(
                    name,
                    self._fmt_num(maximum, compact=True)
                )

        return name

    def _refresh_legend_texts(self):
        for text, line in self._legend_texts.items():
            text.set_text(self._legend_label(line))

    def toggle_legends(self):
        legends = self._legends()

        if not legends:
            self._notify("No legends to toggle.", error=True)
            return

        show = not any(legend.get_visible() for legend in legends)

        for legend in legends:
            legend.set_visible(show)

        self.fig.canvas.draw_idle()

    def toggle_legend_max(self):
        if not self._legend_texts:
            self._notify("No legend entries available.", error=True)
            return

        self._max_in_legend = not self._max_in_legend
        self._refresh_legend_texts()

        self.fig.canvas.draw_idle()

    def rename_legend_entry(self, text):
        line = self._legend_texts.get(text)

        if line is None:
            return

        new_name = self._ask_string(
            "Rename series",
            "New name for this legend entry:",
            self._names[line]
        )

        if new_name is None:
            return

        new_name = new_name.strip()

        if not new_name:
            self._notify("Empty name ignored.", error=True)
            return

        self._names[line] = new_name
        line.set_label(new_name)

        self._refresh_legend_texts()

        if line is self.selected_line:
            self._update_annotation()

        self.fig.canvas.draw_idle()

    # --------------------------------------------------
    # 4. Horizontal reference lines
    # --------------------------------------------------

    def add_horizontal_line(self, event=None):
        ax = getattr(event, "inaxes", None)

        if ax is None or ax not in self.axes:
            ax = self.active_ax

        if ax is None and len(self.axes) == 1:
            ax = self.axes[0]

        if ax is None:
            self._notify(
                "Move the mouse over a subplot, then press D.",
                error=True
            )
            return

        value = self._ask_float(
            "Horizontal reference line",
            "Y-value for the horizontal line:"
        )

        if value is None:
            return

        description = self._ask_string(
            "Horizontal reference line",
            "Annotation (optional - leave empty for none):",
            ""
        )

        artists = [
            ax.axhline(
                value,
                color="black",
                linestyle="--",
                linewidth=1.0,
                zorder=2
            )
        ]

        if description and description.strip():
            artists.append(
                ax.text(
                    0.01,
                    value,
                    description.strip(),
                    transform=ax.get_yaxis_transform(),
                    fontsize=7,
                    color="black",
                    va="bottom",
                    ha="left",
                    zorder=3
                )
            )

        self._hlines.append(artists)
        self.fig.canvas.draw_idle()

    # --------------------------------------------------
    # 5. Copy data
    # --------------------------------------------------

    def copy_selected(self):
        line = self.selected_line

        if line is None:
            self._notify(
                "No line selected - click a line first, then press C.",
                error=True
            )
            return

        try:
            x, y = self._line_series(line)
            n = min(len(x), len(y))

            x_text = self._format_x(
                x[:n],
                compact=False,
                decimal=self.decimal
            )
            y_text = [
                self._fmt_num(v, compact=False, decimal=self.decimal)
                for v in y[:n]
            ]

            header = "{}\t{}".format(
                self._clean_cell(line.axes.get_xlabel()) or "Index",
                self._clean_cell(self._names[line])
            )

            rows = [header]
            rows.extend(
                "{}\t{}".format(a, b)
                for a, b in zip(x_text, y_text)
            )

            self._copy_to_clipboard("\n".join(rows) + "\n")

            self._notify(
                "Copied {:,} rows of '{}' to clipboard.".format(
                    n,
                    self._names[line]
                )
            )

        except Exception as exc:
            self._notify("Copy failed: {}".format(exc), error=True)

    # --------------------------------------------------
    # 6. Figure size
    # --------------------------------------------------

    _SIZE_PATTERN = re.compile(
        r"^\s*(\d+(?:[.,]\d+)?)\s*(?:x|X|\u00d7|\*|;)\s*(\d+(?:[.,]\d+)?)\s*$"
    )

    def change_figure_size(self):
        width, height = (v * 2.54 for v in self.fig.get_size_inches())

        current = "{:.1f} x {:.1f}".format(width, height)
        base = (
            "Current size (width x height, cm): {}\n"
            "Enter new size, e.g. 15.7 x 10:".format(current)
        )

        message = base
        initial = current

        while True:
            answer = self._ask_string(
                "Change figure size",
                message,
                initial
            )

            if answer is None:
                return

            match = self._SIZE_PATTERN.match(answer)

            if match:
                new_width = float(match.group(1).replace(",", "."))
                new_height = float(match.group(2).replace(",", "."))

                if 2.0 <= new_width <= 200.0 and 2.0 <= new_height <= 200.0:
                    break

                error = "Width and height must be between 2 and 200 cm."
            else:
                error = "Use the format 'width x height', e.g. 15.7 x 10."

            initial = answer
            message = "{}\n{}".format(error, base)

        self.fig.set_size_inches(
            new_width / 2.54,
            new_height / 2.54,
            forward=True
        )

        if self._relayout is not None:
            try:
                self._relayout()
            except Exception:
                pass

        self.fig.canvas.draw_idle()


# ======================================================================
# Original tool (plotting logic unchanged; interactive hooks added)
# ======================================================================

# --------------------------------------------------
# Plot styles (module level)
# --------------------------------------------------

LINESTYLES = [
    '-',
    '--',
    ':',
    (0, (5, 2, 1, 2)),
    (0, (8, 2)),
    (0, (3, 1, 1, 1)),
    (0, (5, 1, 1, 1, 1, 1)),
    (0, (2, 2)),
]


def get_style_cycle(arcgis_pro):
    """Return (cmap, linestyles)."""
    cmap = plt.get_cmap("tab10" if True else "Set1")
    return cmap, LINESTYLES


def pick_style(cmap, linestyles, result_index, feature_index):
    """Linestyle follows the result file, color follows the point/profile."""
    color = cmap(feature_index % cmap.N)
    linestyle = linestyles[result_index % len(linestyles)]
    return color, linestyle


class PlotDFSUProfile(object):

    def __init__(self):
        self.label = "Plot DFSU Time Series / Longitudinal Profile"
        self.description = (
            "Extracts DFSU values at a point or along a polyline."
        )
        self.canRunInBackground = False

    # --------------------------------------------------
    # Parameters
    # --------------------------------------------------

    def getParameterInfo(self):

        params = []

        # 0. Input point or polyline
        p = arcpy.Parameter(
            displayName="Input Point / Polyline",
            name="input_features",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input"
        )
        p.filter.list = ["Point", "Polyline"]
        params.append(p)

        # 1. DFSU files (multiple)
        p = arcpy.Parameter(
            displayName="DFSU Flood Results",
            name="dfsu_files",
            datatype="DEFile",
            parameterType="Required",
            direction="Input"
        )
        p.filter.list = ["dfsu"]
        p.multiValue = True
        params.append(p)

        # 2. DFSU field
        p = arcpy.Parameter(
            displayName="DFSU Field",
            name="dfsu_field",
            datatype="GPString",
            parameterType="Required",
            direction="Input"
        )
        p.filter.type = "ValueList"
        p.filter.list = [
            "Total water depth",
            "Surface elevation"
        ]
        p.value = "Total water depth"
        params.append(p)

        # 3. Optional terrain
        p = arcpy.Parameter(
            displayName="Terrain (optional, Raster or TIN)",
            name="terrain",
            datatype="GPString",
            parameterType="Optional",
            direction="Input"
        )
        params.append(p)

        # 4. Polyline sampling interval
        p = arcpy.Parameter(
            displayName="Polyline Sample Spacing (map units)",
            name="sample_spacing",
            datatype="GPDouble",
            parameterType="Optional",
            direction="Input"
        )
        p.value = 5.0
        params.append(p)

        return params

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        return

    def updateMessages(self, parameters):

        if parameters[4].value and parameters[4].value <= 0:
            parameters[4].setErrorMessage(
                "Sample spacing must be greater than zero."
            )

        return

    # --------------------------------------------------
    # Main execution
    # --------------------------------------------------

    def execute(self, parameters, messages):
        libs = import_or_install(["mikeio"])
        mikeio = libs["mikeio"]

        import matplotlib
        matplotlib.use("TkAgg")
        import matplotlib.pyplot as plt
        plt.rcParams.update({'font.size': float(8)})
        plt.rcParams['font.family'] = 'Verdana'
        plt.rcParams['svg.fonttype'] = 'none'

        input_features = parameters[0].valueAsText
        dfsu_files = parameters[1].valueAsText.split(";")
        dfsu_field = parameters[2].valueAsText
        terrain = parameters[3].valueAsText
        sample_spacing = float(parameters[4].value)

        desc = arcpy.Describe(input_features)

        if desc.shapeType not in ["Point", "Polyline"]:
            raise arcpy.ExecuteError(
                "Input must be a Point or Polyline feature class."
            )

        # --------------------------------------------------
        # 1. Read ALL input features
        # --------------------------------------------------

        arcpy.AddMessage("Reading input features...")

        features = []

        with arcpy.da.SearchCursor(
                input_features,
                ["OID@", "SHAPE@"]
        ) as cursor:

            for oid, geometry in cursor:
                features.append((oid, geometry))

        if not features:
            raise arcpy.ExecuteError(
                "Input feature class contains no features."
            )

        arcpy.AddMessage(
            "Input features: {:,}".format(len(features))
        )

        # --------------------------------------------------
        # 2. Read each DFSU and extract data
        # --------------------------------------------------

        results = []

        for dfsu_file in dfsu_files:

            dfsu_file = dfsu_file.strip().replace("'", "")

            if not dfsu_file:
                continue

            arcpy.AddMessage(
                "Reading {}".format(dfsu_file)
            )

            dfs = mikeio.dfsu.Dfsu2DH(dfsu_file)

            # Element coordinates
            element_coordinates = np.asarray(
                dfs.geometry.element_coordinates
            )

            element_xy = element_coordinates[:, :2]

            # Coordinate system
            projection_string = dfs.geometry.projection_string

            if not projection_string:
                raise arcpy.ExecuteError(
                    "Could not determine DFSU coordinate system."
                )

            dfs_sr = arcpy.SpatialReference()
            dfs_sr.loadFromString(projection_string)

            # --------------------------------------------------
            # Build spatial index ONCE per DFSU
            # --------------------------------------------------

            arcpy.AddMessage(
                "Building spatial index..."
            )

            tree = cKDTree(element_xy)

            # --------------------------------------------------
            # Transform features and find elements
            # --------------------------------------------------

            feature_data = []

            for oid, geometry in features:

                geometry = geometry.projectAs(dfs_sr)

                if desc.shapeType == "Point":

                    point = geometry.centroid

                    query_xy = np.array([
                        point.X,
                        point.Y
                    ])

                    _, element_index = tree.query(
                        query_xy,
                        k=1
                    )

                    feature_data.append({
                        "oid": oid,
                        "distances": np.array([0.0]),
                        "element_indices": np.array([element_index]),
                        "query_xy": query_xy.reshape(1, 2)
                    })

                else:

                    line_length = geometry.length

                    if line_length <= 0:
                        continue

                    distances = np.arange(
                        0,
                        line_length,
                        sample_spacing
                    )

                    if len(distances) == 0 or distances[-1] < line_length:
                        distances = np.append(
                            distances,
                            line_length
                        )

                    query_xy = np.empty(
                        (len(distances), 2),
                        dtype=float
                    )

                    for i, distance in enumerate(distances):
                        point = geometry.positionAlongLine(
                            float(distance),
                            False
                        ).firstPoint

                        query_xy[i] = [
                            point.X,
                            point.Y
                        ]

                    _, element_indices = tree.query(
                        query_xy,
                        k=1
                    )

                    feature_data.append({
                        "oid": oid,
                        "distances": distances,
                        "element_indices": element_indices,
                        "query_xy": query_xy
                    })

            # --------------------------------------------------
            # Read selected DFSU item
            # --------------------------------------------------

            matching_items = [
                i for i, item in enumerate(dfs.items)
                if item.name == dfsu_field
            ]

            if not matching_items:
                raise arcpy.ExecuteError(
                    "Could not find DFSU item: {}".format(
                        dfsu_field
                    )
                )

            dfs_read = dfs.read(
                items=matching_items
            )

            dfs_read_data = np.asarray(
                dfs_read[0].to_numpy()
            )

            if dfs_read_data.ndim == 3 and dfs_read_data.shape[1] == 1:
                dfs_read_data = dfs_read_data[:, 0, :]

            if dfs_read_data.ndim != 2:
                raise arcpy.ExecuteError(
                    "Unexpected DFSU data dimensions: {}".format(
                        dfs_read_data.shape
                    )
                )

            times = dfs_read.time

            # --------------------------------------------------
            # Extract values for each feature
            # --------------------------------------------------

            for feature in feature_data:

                element_indices = feature["element_indices"]

                values = dfs_read_data[:, element_indices]

                feature["values"] = values
                feature["times"] = times

                # --------------------------------------------------
                # Optional terrain
                # --------------------------------------------------

                if terrain and dfsu_field == "Total water depth":

                    terrain_z = self.get_terrain_values(
                        terrain,
                        feature["query_xy"],
                        dfs_sr
                    )

                    values += terrain_z[np.newaxis, :]

                    feature["ylabel"] = "Water level [m]"

                elif dfsu_field == "Total water depth":

                    feature["ylabel"] = "Water depth [m]"

                else:

                    feature["ylabel"] = "Surface elevation [m]"

            # --------------------------------------------------
            # Store DFSU results
            # --------------------------------------------------

            results.append({
                "filename": os.path.basename(dfsu_file),
                "times": times,
                "features": feature_data
            })

        # --------------------------------------------------
        # 3. Plot
        # --------------------------------------------------

        if desc.shapeType == "Point":

            self.plot_multiple_points(
                results,
                dfsu_field
            )

        else:

            self.plot_multiple_polylines(
                results,
                dfsu_field
            )

    # --------------------------------------------------
    # Multiple point time series
    # --------------------------------------------------

    def plot_multiple_points(
            self,
            results,
            field
    ):

        fig, ax = plt.subplots(
            figsize=(15.7 / 2.54, 12 / 2.54)
        )

        cmap, linestyles = get_style_cycle(True)

        for result_index, result in enumerate(results):

            filename = result["filename"]

            for feature_index, feature in enumerate(result["features"]):
                values = feature["values"][:, 0]

                label = "OID {} - {}".format(
                    feature["oid"],
                    filename
                )

                color, linestyle = pick_style(
                    cmap, linestyles, result_index, feature_index
                )

                line, = ax.plot(
                    feature["times"],
                    values,
                    linewidth=1.2,
                    color=color,
                    linestyle=linestyle,
                    label=label
                )

                # Interactive: attach original data + series label
                InteractivePlotTools.attach_line_data(
                    line,
                    x=feature["times"],
                    y=values,
                    label=label
                )

        ax.set_title(field)
        ax.set_xlabel("Time")
        ax.set_ylabel(field)

        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7)

        fig.autofmt_xdate()
        fig.tight_layout()

        # Interactive: install after all plots and legends exist
        InteractivePlotTools(
            fig,
            log=arcpy.AddMessage,
            relayout=fig.tight_layout
        ).install()

        plt.show()

    # --------------------------------------------------
    # Multiple animated longitudinal profiles
    # --------------------------------------------------

    def plot_multiple_polylines(
            self,
            results,
            field
    ):

        fig, ax = plt.subplots(
            figsize=(15.7 / 2.54, 12 / 2.54)
        )

        fig.subplots_adjust(
            bottom=0.23
        )

        cmap, linestyles = get_style_cycle(True)

        # All profile series
        current_lines = []

        # All maximum profile series
        max_lines = []

        # --------------------------------------------------
        # Plot maximum profiles and initial profiles
        # --------------------------------------------------

        for result_index, result in enumerate(results):

            filename = result["filename"]

            for feature_index, feature in enumerate(result["features"]):
                distances = feature["distances"]
                values = feature["values"]

                max_profile = np.max(
                    values,
                    axis=0
                )

                label = "OID {} - {}".format(
                    feature["oid"],
                    filename
                )

                color, linestyle = pick_style(
                    cmap, linestyles, result_index, feature_index
                )

                # Maximum profile: same color/linestyle as its series,
                # but thicker and semi-transparent so it's distinguishable
                max_line, = ax.plot(
                    distances,
                    max_profile,
                    color=color,
                    linestyle=linestyle,
                    linewidth=2.4,
                    alpha=0.4,
                    label="Maximum - {}".format(label)
                )

                max_lines.append(max_line)

                InteractivePlotTools.attach_line_data(
                    max_line,
                    x=distances,
                    y=max_profile,
                    label="Maximum - {}".format(label)
                )

                # Current (animated) profile
                current_line, = ax.plot(
                    distances,
                    values[0],
                    linewidth=1.2,
                    color=color,
                    linestyle=linestyle,
                    label=label
                )

                # y=None -> read the profile currently displayed;
                # maximum legend uses all time steps.
                InteractivePlotTools.attach_line_data(
                    current_line,
                    x=distances,
                    y=None,
                    label=label,
                    y_for_max=values
                )

                current_lines.append({
                    "line": current_line,
                    "values": values,
                    "times": feature["times"],
                    "label": label
                })

        ax.set_xlabel("Distance along polyline [map units]")
        ax.set_ylabel(field)

        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=6)

        # Interactive: install after all plots and legends exist
        # (the slider / button axes created below are not touched)
        tools = InteractivePlotTools(
            fig,
            log=arcpy.AddMessage
        ).install()

        # --------------------------------------------------
        # Time slider
        # --------------------------------------------------

        slider_ax = fig.add_axes([
            0.15,
            0.09,
            0.65,
            0.035
        ])

        # Assume common timestep count
        n_times = len(current_lines[0]["times"])

        time_slider = Slider(
            slider_ax,
            "Timestep",
            0,
            n_times - 1,
            valinit=0,
            valstep=1
        )

        # --------------------------------------------------
        # Play / pause
        # --------------------------------------------------

        button_ax = fig.add_axes([
            0.83,
            0.065,
            0.13,
            0.075
        ])

        play_button = Button(
            button_ax,
            "Play"
        )

        # --------------------------------------------------
        # Update all profiles simultaneously
        # --------------------------------------------------

        def update_frame(frame):

            frame = int(frame)

            for entry in current_lines:
                entry["line"].set_ydata(
                    entry["values"][frame]
                )

            # Use the first series for displayed time
            ax.set_title(
                "{} - {}".format(
                    field,
                    current_lines[0]["times"][frame]
                )
            )

            time_slider.eventson = False
            time_slider.set_val(frame)
            time_slider.eventson = True

            # Keep the selected-point annotation on the animated profile
            tools.refresh()

            return [entry["line"] for entry in current_lines]

        def slider_changed(value):

            update_frame(int(value))
            fig.canvas.draw_idle()

        time_slider.on_changed(slider_changed)

        # --------------------------------------------------
        # Animation
        # --------------------------------------------------

        animation = FuncAnimation(
            fig,
            update_frame,
            frames=n_times,
            interval=250,
            repeat=True,
            blit=False,
            cache_frame_data=False
        )

        animation.event_source.stop()

        playing = [False]

        def toggle_play(event):

            if playing[0]:

                animation.event_source.stop()
                playing[0] = False
                play_button.label.set_text("Play")

            else:

                animation.event_source.start()
                playing[0] = True
                play_button.label.set_text("Pause")

            fig.canvas.draw_idle()

        play_button.on_clicked(toggle_play)

        plt.show()

        return animation
    
class PlotLatLinkOutflow(object):
    def __init__(self):
        self.label = "Plot Left/Right Lateral Link Outflow"
        self.description = ("Plots LeftLatLinkOutflow and RightLatLinkOutflow "
                            "for the selected pipes from RES1D result files.")
        self.canRunInBackground = False

    def getParameterInfo(self):
        pipe_layers = arcpy.Parameter(
            displayName="Pipe feature layers",
            name="pipe_layers",
            datatype="GPFeatureLayer",
            parameterType="Optional",
            multiValue=True,
            direction="Input")

        result_files = arcpy.Parameter(
            displayName="RES1D Network Result Files",
            name="result_files",
            datatype="File",
            multiValue=True,
            parameterType="Optional",
            direction="Input")
        result_files.filter.list = ["res1d"]

        stop_updating = arcpy.Parameter(
            displayName="Stop Updating Parameters",
            name="stop_updating",
            datatype="Boolean",
            parameterType="Derived",
            direction="Output")
        stop_updating.enabled = False

        date_filter = arcpy.Parameter(
            displayName="Filter results to these dates (StartDate - EndDate)",
            name="date_filter",
            datatype="String",
            parameterType="Optional",
            direction="Input")
        date_filter.category = "Filter results"

        step_every = arcpy.Parameter(
            displayName="Step every",
            name="step_every",
            datatype="GPLong",
            parameterType="Optional",
            direction="Input")
        step_every.value = 1
        step_every.category = "Filter results"

        font_size = arcpy.Parameter(
            displayName="Font Size",
            name="font_size",
            datatype="GPDouble",
            parameterType="Required",
            direction="Input")
        font_size.value = 7.0
        font_size.category = "Plot Settings"

        display_l_per_s = arcpy.Parameter(
            displayName="Display in L/s (otherwise m³/s)",
            name="display_l_per_s",
            datatype="GPBoolean",
            parameterType="Optional",
            direction="Input")
        display_l_per_s.value = True
        display_l_per_s.category = "Plot Settings"

        display_accumulated = arcpy.Parameter(
            displayName="Display Accumulated Volume in the legend",
            name="display_accumulated",
            datatype="GPBoolean",
            parameterType="Optional",
            direction="Input")
        display_accumulated.value = False
        display_accumulated.category = "Additional Settings"

        return [pipe_layers, result_files, stop_updating, date_filter,
                step_every, font_size, display_l_per_s, display_accumulated]

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        pipe_layers, result_files, stop_updating = parameters[0], parameters[1], parameters[2]

        if result_files.Values:
            result_files.Value = [str(v).replace('"', '') for v in result_files.Values]

        if not stop_updating.Value:
            stop_updating.Value = True

            # Pre-fill with selected polyline layers from the map
            polyline_layers = []
            try:
                if True:
                    aprx = arcpymapping.ArcGISProject("CURRENT")
                    layers = aprx.activeMap.listLayers()
                else:
                    mxd = arcpy.mapping.MapDocument("CURRENT")
                    layers = arcpy.mapping.ListLayers(mxd)
                for layer in layers:
                    try:
                        if layer.getSelectionSet() and arcpy.Describe(layer).shapeType == "Polyline":
                            polyline_layers.append(layer.longName)
                    except Exception:
                        pass
            except Exception:
                pass

            if polyline_layers and not pipe_layers.ValueAsText:
                pipe_layers.value = "; ".join(polyline_layers)

            # Try to find the res1d path from the metadata table next to the layer's gdb
            if pipe_layers.ValueAsText and not result_files.value and ".gdb" in pipe_layers.ValueAsText:
                try:
                    first_layer = pipe_layers.values[0]
                    metadata_filepath = os.path.join(
                        os.path.dirname(first_layer.dataSource), "metadata")
                    if arcpy.Exists(metadata_filepath):
                        res1d_filepath = next(
                            arcpy.da.SearchCursor(metadata_filepath, ["res1d_path"]))[0]
                        if arcpy.Exists(res1d_filepath):
                            result_files.Value = [res1d_filepath]
                except Exception:
                    pass

        # Typing "s" in the result files box triggers automatic file selection
        if (result_files.ValueAsText
                and result_files.ValueAsText.split(";")[0].lower() == "s"):
            layer_folder = get_first_layer_folder(
                [p for p in (pipe_layers.values or [])] and [_Wrap(pipe_layers.values[0])] or [])
            if layer_folder:
                res1d_files = find_res1d_files(layer_folder)
                if res1d_files:
                    selected = select_res1d_files(res1d_files)
                    if selected:
                        result_files.Value = selected
        return

    def updateMessages(self, parameters):
        return

    # ------------------------------------------------------------------
    def execute(self, parameters, messages):
        import matplotlib
        matplotlib.use("TkAgg")
        import matplotlib.dates as dates
        import matplotlib.pyplot as plt
        import numpy as np
        import pandas as pd
        import gc
        from matplotlib.ticker import FuncFormatter, MaxNLocator

        SIDES = ["LeftLatLinkOutflow", "RightLatLinkOutflow"]
        SIDE_LINESTYLES = {"LeftLatLinkOutflow": "-", "RightLatLinkOutflow": "--"}
        # --------------------------------------------------------------
        # Parameters
        # --------------------------------------------------------------
        pipe_layers = parameters[0].Values or []
        result_files = [f.replace("'", "")
                        for f in (parameters[1].ValueAsText or "").split(";") if f]
        date_filter = parameters[3].ValueAsText
        step_every = parameters[4].Value
        font_size = float(parameters[5].Value)
        to_l_per_s = bool(parameters[6].Value)
        display_accumulated = bool(parameters[7].Value)

        step = step_every if step_every and step_every > 1 else None
        scale = 1e3 if to_l_per_s else 1.0

        if not pipe_layers:
            arcpy.AddError("No pipe layers selected.")
            return
        if not result_files:
            arcpy.AddError("No RES1D result files selected.")
            return

        res1d = import_or_install(["mikeio1d"])["mikeio1d"].res1d
        Res1D = res1d.Res1D

        # --------------------------------------------------------------
        # Helpers
        # --------------------------------------------------------------
        def parse_date(text):
            text = text.strip()
            if text.isdigit() and len(text) == 4:
                return datetime.datetime(int(text), 1, 1)
            for fmt in ("%d-%m-%Y", "%d/%m/%Y", "%d.%m.%Y",
                        "%d-%m-%y", "%d/%m/%y", "%d.%m.%y",
                        "%d-%m", "%d/%m", "%d.%m",
                        "%Y-%m-%d"):
                try:
                    parsed = datetime.datetime.strptime(text, fmt)
                except ValueError:
                    continue
                if parsed.year == 1900:
                    parsed = parsed.replace(year=datetime.datetime.now().year)
                return parsed
            raise ValueError("Failed to interpret date: {}".format(text))

        def read_muids(layer):
            with arcpy.da.SearchCursor(layer, ["MUID"]) as cursor:
                return [row[0] for row in cursor]

        def insert_gaps(series, gap_threshold):
            """x/y arrays with a NaT/NaN inserted after every gap > gap_threshold seconds."""
            x = series.index.to_numpy()
            y = series.to_numpy(dtype=float)
            if not isinstance(series.index, pd.DatetimeIndex):
                return x, y
            gaps = np.flatnonzero(np.diff(x) > np.timedelta64(int(gap_threshold), "s")) + 1
            return np.insert(x, gaps, np.datetime64("NaT")), np.insert(y, gaps, np.nan)

        def y_formatter(value, pos):
            text = "{:.3f}".format(value).rstrip("0").rstrip(".")
            return "0" if text == "-0" else text

        def build_file_tags(paths):
            """Short unique tag per result file; parent folders are prepended only on collisions."""
            def strip(name):
                return name.replace(" - Result Files", "")

            def tidy(name):
                return (strip(name).replace("Base", "").replace(".res1d", "")
                        .replace("Default_Network_HD", "")) or name

            parts = [os.path.normpath(p).split(os.sep) for p in paths]
            depth = [1] * len(paths)
            while True:
                tags = ["/".join([strip(f) for f in p[len(p) - d:-1]] + [tidy(p[-1])])
                        for p, d in zip(parts, depth)]
                clashing = [i for i, t in enumerate(tags)
                            if tags.count(t) > 1 and depth[i] < len(parts[i])]
                if not clashing:
                    return dict(zip(paths, tags))
                for i in clashing:
                    depth[i] += 1

        # --------------------------------------------------------------
        # Time filter and selected pipes
        # --------------------------------------------------------------
        time_filter = None
        if date_filter:
            time_filter = tuple(parse_date(s) for s in date_filter.split(" - "))
            arcpy.AddMessage("Filtering to Start: {:%Y-%m-%d %H:%M:%S}, End: {:%Y-%m-%d %H:%M:%S}"
                             .format(*time_filter))

        pipes_selected = []
        for layer in pipe_layers:
            pipes_selected += read_muids(layer)
        pipes_selected = list(dict.fromkeys(pipes_selected))  # dedupe, keep order

        if not pipes_selected:
            arcpy.AddError("No pipes selected in the pipe layers.")
            return

        file_tags = build_file_tags(result_files) if len(result_files) > 1 else {}

        # --------------------------------------------------------------
        # Figure
        # --------------------------------------------------------------
        plt.close("all")
        plt.rcParams.update({"font.size": font_size,
                             "font.family": "Verdana",
                             "svg.fonttype": "none"})

        width_in = 15.7 / 2.54
        fig, ax = plt.subplots(figsize=(width_in, width_in), dpi=300)
        ax.set_ylabel("Laterært udløb [{}]".format("L/s" if to_l_per_s else "m³/s"))

        cmap = plt.get_cmap("tab10" if True else "Set1")
        file_linewidths = [0.8, 1.4, 0.6, 1.1]
        n_lines = 0

        # --------------------------------------------------------------
        # Read & plot
        # --------------------------------------------------------------
        arcpy.SetProgressor("step", "Reading result files", 0, len(result_files), 1)

        for file_i, path in enumerate(result_files):
            arcpy.SetProgressorLabel("Reading {}".format(os.path.basename(path)))
            arcpy.SetProgressorPosition(file_i)

            if not path.lower().endswith(".res1d"):
                arcpy.AddWarning("Unsupported result file type, skipping: {}".format(path))
                continue

            res = Res1D(path, reaches=pipes_selected, time=time_filter,
                        step_every=step, derived_quantities=[])
            tag = file_tags.get(path)
            linewidth = file_linewidths[file_i % len(file_linewidths)]

            try:
                for pipe_i, muid in enumerate(pipes_selected):
                    color = cmap((file_i * len(pipes_selected) + pipe_i) % cmap.N)

                    try:
                        reach = res.reaches[muid]
                    except Exception:
                        arcpy.AddWarning("Pipe '{}' not found in {}".format(muid, os.path.basename(path)))
                        continue

                    for side in SIDES:
                        try:
                            df = getattr(reach, side).read()
                        except Exception as exc:
                            arcpy.AddWarning("Could not read {} for '{}' in {}: {}"
                                             .format(side, muid, os.path.basename(path), exc))
                            continue

                        if df is None or df.empty:
                            continue

                        for col in df.columns:
                            label = str(col)
                            if tag:
                                label = "{} ({})".format(label, tag)

                            x, y = insert_gaps(df[col], gap_threshold=30 * 60)

                            if display_accumulated:
                                ok = pd.notna(x) & pd.notna(y)
                                if ok.sum() > 1:
                                    seconds = (x[ok] - x[ok][0]) / np.timedelta64(1, "s")
                                    integrate = getattr(np, "trapezoid", None) or np.trapz
                                    label += " (%1.1f m³)" % integrate(y[ok], seconds)

                            y_plot = y * scale
                            line, = ax.plot(x, y_plot, label=label, color=color,
                                            linestyle=SIDE_LINESTYLES[side], linewidth=linewidth)
                            InteractivePlotTools.attach_line_data(line, x=x, y=y_plot, label=label)
                            n_lines += 1
            finally:
                del res
                gc.collect()

        if n_lines == 0:
            plt.close(fig)
            arcpy.AddError("No data found for the selected pipes.")
            return

        # --------------------------------------------------------------
        # Axis formatting + legend
        # --------------------------------------------------------------
        arcpy.SetProgressor("default", "Showing plot")

        ax.legend()
        ax.legend().set_visible(n_lines <= 6)
        ax.xaxis.set_major_locator(dates.AutoDateLocator(interval_multiples=True))
        ax.yaxis.set_major_formatter(FuncFormatter(y_formatter))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.grid(which="major", linestyle="--", alpha=0.7)

        fig.tight_layout()
        fig.autofmt_xdate()

        InteractivePlotTools(
            fig,
            log=arcpy.AddMessage,
            relayout=fig.tight_layout,
        ).install()

        plt.show()