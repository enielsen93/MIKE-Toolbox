# -*- coding: utf-8 -*-
"""
ArcGIS Pro Python toolbox: API data download and terrain profiling

Tool 1: Retrieve Terrain from DHM downloads dhm_terraen from the Datafordeler WCS service.
Tool 2: Draw Longitudinal Profile samples a terrain raster along a dissolved polyline.
Tool 3: Retrieve Matrikeldata downloads current cadastral parcels from Datafordeler WFS.

Install/use:
2. In ArcGIS Pro, add the toolbox (Catalog > Toolboxes > Add Toolbox).
3. Run one of the tools in the toolbox.
"""

import os
import math
import tempfile
import urllib.parse
import urllib.request
import urllib.error

import arcpy
import sys
import json
import subprocess



class Toolbox(object):
    def __init__(self):
        self.label = "17) Download data from API"
        self.alias = "download_data_from_api"
        self.tools = [RetrieveTerrainFromDHM, DrawLongitudinalProfile]


class RetrieveTerrainFromDHM(object):
    def __init__(self):
        self.label = "1) Retrieve Terrain from DHM"
        self.description = (
            "Downloads DHM terraen from Datafordeler as a GeoTIFF "
            "for the selected map extent."
        )
        self.canRunInBackground = True

    def getParameterInfo(self):
        extent = arcpy.Parameter(
            displayName="Extent",
            name="extent",
            datatype="GPExtent",
            parameterType="Required",
            direction="Input",
        )
        extent.description = (
            "Area to download. The extent is transformed to EPSG:25832 "
            "when necessary."
        )

        cell_size = arcpy.Parameter(
            displayName="Cell size (metres)",
            name="cell_size",
            datatype="GPDouble",
            parameterType="Required",
            direction="Input",
        )
        cell_size.value = 0.4
        cell_size.description = (
            "Requested output pixel size. Width and height are calculated "
            "from the extent and this cell size."
        )

        api_key = arcpy.Parameter(
            displayName="Datafordeler API key",
            name="api_key",
            datatype="GPString",
            parameterType="Required",
            direction="Input",
        )
        api_key.value = os.environ.get("DATAFORDELER_API_KEY", "ZXYNVWicLzaZJ0E4waJGI4FXSh4XiA5OSWJZgjhXXD6bIJDSx1dmFw5qqNZ0UdwE5PcML8lTNga6M7bmUjNBY6oUpWL64FXUR")
        api_key.description = (
            "API key for Datafordeler. You can set the "
            "DATAFORDELER_API_KEY environment variable instead."
        )

        output_raster = arcpy.Parameter(
            displayName="Output DHM raster",
            name="output_raster",
            datatype="DERasterDataset",
            parameterType="Required",
            direction="Output",
        )
        output_raster.description = (
            "Output GeoTIFF. By default, it is saved in the ArcGIS Pro "
            "project folder as DHM_terraen.tif."
        )

        return [extent, cell_size, api_key, output_raster]

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        # Default output to the current project's home folder.
        output_parameter = parameters[3]
        if not output_parameter.altered:
            try:
                aprx = arcpy.mp.ArcGISProject("CURRENT")
                project_folder = aprx.homeFolder
                if not project_folder:
                    project_folder = os.path.dirname(aprx.filePath)
            except Exception:
                project_folder = arcpy.env.workspace or os.getcwd()

            if not project_folder or not os.path.isdir(project_folder):
                project_folder = os.getcwd()

            output_parameter.value = os.path.join(
                project_folder, "DHM_terraen.tif"
            )

        return

    def updateMessages(self, parameters):
        cell_size = parameters[1]
        if cell_size.value is not None and float(cell_size.value) <= 0:
            cell_size.setErrorMessage("Cell size must be greater than zero.")

        api_key = parameters[2]
        if not (api_key.valueAsText or "").strip():
            api_key.setErrorMessage(
                "Enter an API key or set DATAFORDELER_API_KEY "
                "as an environment variable."
            )
        return

    def execute(self, parameters, messages):
        extent = parameters[0].value
        cell_size = float(parameters[1].valueAsText)
        api_key = (parameters[2].valueAsText or "").strip()
        output_path = parameters[3].valueAsText

        if extent is None:
            raise arcpy.ExecuteError("A valid extent is required.")
        if cell_size <= 0:
            raise arcpy.ExecuteError("Cell size must be greater than zero.")
        if not api_key:
            raise arcpy.ExecuteError("A Datafordeler API key is required.")

        # The service request is explicitly made in UTM zone 32N.
        target_sr = arcpy.SpatialReference(25832)
        extent_sr = getattr(extent, "spatialReference", None)

        if extent_sr and extent_sr.factoryCode != 25832:
            extent = extent.projectAs(target_sr)
        elif not extent_sr or extent_sr.name == "Unknown":
            arcpy.AddWarning(
                "The input extent has no known spatial reference. "
                "It is assumed to already be in EPSG:25832."
            )

        xmin = float(extent.XMin)
        ymin = float(extent.YMin)
        xmax = float(extent.XMax)
        ymax = float(extent.YMax)

        if xmax <= xmin or ymax <= ymin:
            raise arcpy.ExecuteError("The extent has zero or negative area.")

        width = max(1, int(math.ceil((xmax - xmin) / cell_size)))
        height = max(1, int(math.ceil((ymax - ymin) / cell_size)))

        params = {
            "apikey": api_key,
            "COVERAGE": "dhm_terraen",
            "SERVICE": "WCS",
            "REQUEST": "GetCoverage",
            "VERSION": "1.0.0",
            "STYLE": "default",
            "FORMAT": "GTiff",
            "BBOX": "{},{},{},{}".format(xmin, ymin, xmax, ymax),
            "CRS": "EPSG:25832",
            "RESPONSE_CRS": "EPSG:25832",
            "WIDTH": str(width),
            "HEIGHT": str(height),
        }

        base_url = (
            "https://wcs.datafordeler.dk/DHMNedboer/dhm_wcs/1.0.0/WCS"
        )
        request_url = base_url + "?" + urllib.parse.urlencode(params)

        output_folder = os.path.dirname(os.path.abspath(output_path))
        if not os.path.isdir(output_folder):
            os.makedirs(output_folder)

        arcpy.AddMessage("Request extent (EPSG:25832):")
        arcpy.AddMessage("  X: {} to {}".format(xmin, xmax))
        arcpy.AddMessage("  Y: {} to {}".format(ymin, ymax))
        arcpy.AddMessage(
            "Requested raster dimensions: {} x {} pixels".format(
                width, height
            )
        )
        arcpy.AddMessage("Downloading DHM terraen from Datafordeler...")

        # Download to a temporary file first, so a failed request does not
        # leave a partial/corrupt file at the requested output location.
        temp_path = None
        try:
            request = urllib.request.Request(
                request_url,
                headers={"User-Agent": "ArcGIS-Pro-Datafordeler-Toolbox/1.0"},
            )
            with urllib.request.urlopen(request, timeout=300) as response:
                content_type = response.headers.get("Content-Type", "")
                payload = response.read()

            # WCS errors may be returned as XML even when the HTTP status is 200.
            if not payload:
                raise RuntimeError("The WCS service returned an empty response.")

            if (
                b"ServiceException" in payload
                or b"ExceptionReport" in payload
                or "xml" in content_type.lower()
            ):
                message = payload[:4000].decode("utf-8", errors="replace")
                raise RuntimeError(
                    "The WCS service returned an error instead of a GeoTIFF:\n"
                    + message
                )

            # Basic TIFF signature check (classic TIFF or BigTIFF, either endian).
            if not (
                payload.startswith(b"II*\x00")
                or payload.startswith(b"MM\x00*")
                or payload.startswith(b"II+\x00")
                or payload.startswith(b"MM\x00+")
            ):
                preview = payload[:500].decode("utf-8", errors="replace")
                raise RuntimeError(
                    "The response does not appear to be a TIFF file. "
                    "Response begins:\n{}".format(preview)
                )

            fd, temp_path = tempfile.mkstemp(
                suffix=".tif", dir=output_folder
            )
            os.close(fd)
            with open(temp_path, "wb") as f:
                f.write(payload)

            # Let ArcGIS validate/read the downloaded raster before replacing
            # any existing output.
            raster = arcpy.Raster(temp_path)
            del raster

            if arcpy.Exists(output_path):
                arcpy.management.Delete(output_path)

            arcpy.management.CopyRaster(
                temp_path,
                output_path,
                pixel_type="",
                scale_pixel_value="NONE",
                format="TIFF",
            )

        except urllib.error.HTTPError as exc:
            details = exc.read(4000).decode("utf-8", errors="replace")
            raise arcpy.ExecuteError(
                "Datafordeler HTTP error {}: {}\n{}".format(
                    exc.code, exc.reason, details
                )
            )
        except urllib.error.URLError as exc:
            raise arcpy.ExecuteError(
                "Could not connect to Datafordeler: {}".format(exc.reason)
            )
        except Exception as exc:
            raise arcpy.ExecuteError(str(exc))
        finally:
            if temp_path and os.path.exists(temp_path):
                try:
                    os.remove(temp_path)
                except OSError:
                    pass

        arcpy.AddMessage("DHM downloaded successfully:")
        arcpy.AddMessage(output_path)
        arcpy.SetParameterAsText(3, output_path)

class DrawLongitudinalProfile(object):
    DEFAULT_API_KEY = "ZXYNVWicLzaZJ0E4waJGI4FXSh4XiA5OSWJZgjhXXD6bIJDSx1dmFw5qqNZ0UdwE5PcML8lTNga6M7bmUjNBY6oUpWL64FXUR"
    WCS_URL = "https://wcs.datafordeler.dk/DHMNedboer/dhm_wcs/1.0.0/WCS"
    COLORS = ["#0072CE", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
              "#56B4E9", "#F0E442", "#000000"]

    def __init__(self):
        self.label = "2) Draw Longitudinal Profile"
        self.description = (
            "Dissolves the input polyline, samples one or more terrain rasters/TINs "
            "along it, and opens a longitudinal profile plot. Rasters are sampled "
            "without Spatial Analyst; TINs use 3D Analyst. If no terrain is supplied, "
            "it retrieves dhm_terraen first."
        )
        # Tk requires an interactive, foreground process.
        self.canRunInBackground = False

    def getParameterInfo(self):
        input_lines = arcpy.Parameter(
            displayName="Input polyline", name="input_lines",
            datatype="GPFeatureLayer", parameterType="Required", direction="Input")
        input_lines.filter.list = ["Polyline"]
        input_lines.description = "One or more polyline features; they are dissolved before sampling."

        input_raster = arcpy.Parameter(
            displayName="Terrain rasters or TINs (optional)", name="input_raster",
            datatype=["GPRasterLayer", "GPTinLayer"], parameterType="Optional",
            direction="Input", multiValue=True)
        input_raster.description = (
            "One or more terrain rasters or TINs used for sampling. Each is drawn as its "
            "own profile. Leave empty to download dhm_terraen from Datafordeler for the "
            "polyline extent. The first surface defines the coordinate system used for "
            "measuring distance."
        )

        api_key = arcpy.Parameter(
            displayName="Datafordeler API key (used only when no terrain is supplied)",
            name="api_key", datatype="GPString", parameterType="Optional", direction="Input")
        api_key.value = os.environ.get("DATAFORDELER_API_KEY", self.DEFAULT_API_KEY)

        cell_size = arcpy.Parameter(
            displayName="Downloaded terrain cell size (metres)", name="cell_size",
            datatype="GPDouble", parameterType="Optional", direction="Input")
        cell_size.value = 0.4
        cell_size.description = "Used only when no terrain is supplied."

        sample_interval = arcpy.Parameter(
            displayName="Sample interval (metres)", name="sample_interval",
            datatype="GPDouble", parameterType="Required", direction="Input")
        sample_interval.value = 1.0
        return [input_lines, input_raster, api_key, cell_size, sample_interval]

    def isLicensed(self):
        # 3D Analyst is only checked out at run time, and only if a TIN is supplied.
        return True

    def updateMessages(self, parameters):
        if parameters[3].value is not None and float(parameters[3].value) <= 0:
            parameters[3].setErrorMessage("Downloaded terrain cell size must be greater than zero.")
        if parameters[4].value is not None and float(parameters[4].value) <= 0:
            parameters[4].setErrorMessage("Sample interval must be greater than zero.")
        if not parameters[1].values and not (parameters[2].valueAsText or "").strip():
            parameters[2].setErrorMessage("An API key is required when no terrain is supplied.")
        return

    # ------------------------------------------------------------------ helpers

    @staticmethod
    def _get_surfaces(parameter):
        """Return the multi-value parameter as a list of strings."""
        if not parameter.values:
            return []
        surfaces = []
        for value in parameter.values:
            text = str(value).strip().strip("'\"")
            if text:
                surfaces.append(text)
        return surfaces

    @staticmethod
    def _is_tin(surface):
        try:
            return arcpy.Describe(surface).dataType in ("Tin", "TinLayer")
        except Exception:
            return False

    @staticmethod
    def _make_labels(surfaces):
        """Short, unique labels for the legend."""
        labels, seen = [], {}
        for surface in surfaces:
            base = os.path.splitext(os.path.basename(surface.rstrip("\\/")))[0] or surface
            seen[base] = seen.get(base, 0) + 1
            labels.append(base if seen[base] == 1 else "{} ({})".format(base, seen[base]))
        return labels

    @staticmethod
    def _same_sr(a, b):
        try:
            return a.exportToString() == b.exportToString()
        except Exception:
            return False

    @staticmethod
    def _build_samples(lines_fc, sr, interval):
        """Return a list of (cumulative_distance, x, y) along all line parts."""
        samples = []
        cumulative = 0.0
        with arcpy.da.SearchCursor(lines_fc, ["SHAPE@"]) as cursor:
            for (geometry,) in cursor:
                for part in geometry:
                    vertices = [p for p in part if p]
                    if len(vertices) < 2:
                        continue
                    part_line = arcpy.Polyline(arcpy.Array(vertices), sr)
                    length = part_line.length
                    if length <= 0:
                        continue
                    d = 0.0
                    while d < length:
                        pt = part_line.positionAlongLine(d, False).centroid
                        samples.append((cumulative + d, pt.X, pt.Y))
                        d += interval
                    pt = part_line.positionAlongLine(length, False).centroid
                    samples.append((cumulative + length, pt.X, pt.Y))
                    cumulative += length
        return samples

    def _points_in_sr(self, samples, src_sr, dst_sr):
        """Return [(x, y), ...] for the samples in the surface's coordinate system."""
        if self._same_sr(src_sr, dst_sr):
            return [(x, y) for _, x, y in samples]
        points = []
        for _, x, y in samples:
            p = arcpy.PointGeometry(arcpy.Point(x, y), src_sr).projectAs(dst_sr).firstPoint
            points.append((p.X, p.Y))
        return points

    def _sample_surface(self, surface, points, sr):
        """Return one elevation (or None) per point, in order."""
        if self._is_tin(surface):
            return self._sample_tin(surface, points, sr)

        values = []
        for x, y in points:
            result = arcpy.management.GetCellValue(surface, "{} {}".format(x, y), "1")
            try:
                values.append(float(result.getOutput(0)))
            except (TypeError, ValueError):
                values.append(None)
        return values

    @staticmethod
    def _sample_tin(tin, points, sr):
        """Sample a TIN for all points with one InterpolateShape run (3D Analyst).

        The 3D extension must already be checked out by the caller.
        """
        in_fc = "memory\\tin_sample_pts"
        out_fc = "memory\\tin_sample_pts_z"
        try:
            for fc in (in_fc, out_fc):
                if arcpy.Exists(fc):
                    arcpy.management.Delete(fc)

            arcpy.management.CreateFeatureclass("memory", "tin_sample_pts", "POINT", spatial_reference=sr)
            arcpy.management.AddField(in_fc, "SID", "LONG")

            ext = arcpy.Describe(tin).extent
            with arcpy.da.InsertCursor(in_fc, ["SHAPE@XY", "SID"]) as cur:
                for i, (x, y) in enumerate(points):
                    if ext.XMin <= x <= ext.XMax and ext.YMin <= y <= ext.YMax:
                        cur.insertRow([(x, y), i])

            arcpy.ddd.InterpolateShape(tin, in_fc, out_fc)

            z_by_id = {}
            with arcpy.da.SearchCursor(out_fc, ["SID", "SHAPE@Z"]) as cur:
                for sid, z in cur:
                    if z is not None and z == z:  # z == z filters NaN
                        z_by_id[sid] = float(z)

            return [z_by_id.get(i) for i in range(len(points))]
        finally:
            for fc in (in_fc, out_fc):
                try:
                    if arcpy.Exists(fc):
                        arcpy.management.Delete(fc)
                except Exception:
                    pass

    def _download_terrain(self, extent, api_key, cell_size, destination):
        """Download dhm_terraen for an EPSG:25832 extent using WCS."""
        target_sr = arcpy.SpatialReference(25832)
        extent_sr = getattr(extent, "spatialReference", None)
        if extent_sr and extent_sr.factoryCode != 25832:
            extent = extent.projectAs(target_sr)
        elif not extent_sr or extent_sr.name == "Unknown":
            raise arcpy.ExecuteError("The line extent must have a known spatial reference for automatic download.")
        xmin, ymin, xmax, ymax = extent.XMin, extent.YMin, extent.XMax, extent.YMax
        if xmax <= xmin or ymax <= ymin:
            raise arcpy.ExecuteError("The polyline extent has zero or negative area.")
        width = max(1, int(math.ceil((xmax - xmin) / cell_size)))
        height = max(1, int(math.ceil((ymax - ymin) / cell_size)))
        params = {
            "apikey": api_key, "COVERAGE": "dhm_terraen", "SERVICE": "WCS",
            "REQUEST": "GetCoverage", "VERSION": "1.0.0", "STYLE": "default",
            "FORMAT": "GTiff", "BBOX": "{},{},{},{}".format(xmin, ymin, xmax, ymax),
            "CRS": "EPSG:25832", "RESPONSE_CRS": "EPSG:25832",
            "WIDTH": str(width), "HEIGHT": str(height),
        }
        arcpy.AddMessage("No terrain supplied; downloading dhm_terraen from Datafordeler...")
        request = urllib.request.Request(self.WCS_URL + "?" + urllib.parse.urlencode(params),
                                         headers={"User-Agent": "ArcGIS-Pro-Datafordeler-Toolbox/1.0"})
        try:
            with urllib.request.urlopen(request, timeout=300) as response:
                content_type = response.headers.get("Content-Type", "")
                payload = response.read()
        except urllib.error.HTTPError as exc:
            raise arcpy.ExecuteError("Datafordeler HTTP error {}: {}".format(exc.code, exc.reason))
        except urllib.error.URLError as exc:
            raise arcpy.ExecuteError("Could not connect to Datafordeler: {}".format(exc.reason))
        if not payload or b"ServiceException" in payload or b"ExceptionReport" in payload or "xml" in content_type.lower():
            detail = payload[:2000].decode("utf-8", errors="replace") if payload else "empty response"
            raise arcpy.ExecuteError("Datafordeler returned an error instead of a GeoTIFF:\n" + detail)
        if not (payload.startswith(b"II*\x00") or payload.startswith(b"MM\x00*") or
                payload.startswith(b"II+\x00") or payload.startswith(b"MM\x00+")):
            raise arcpy.ExecuteError("Datafordeler response does not appear to be a TIFF file.")
        with open(destination, "wb") as output_file:
            output_file.write(payload)
        # Validate that ArcGIS can read the temporary terrain raster.
        raster = arcpy.Raster(destination)
        del raster
        return destination

    # ------------------------------------------------------------------ execute

    def execute(self, parameters, messages):
        input_lines = parameters[0].valueAsText
        surfaces = self._get_surfaces(parameters[1])
        api_key = (parameters[2].valueAsText or "").strip()
        cell_size = float(parameters[3].value) if parameters[3].value is not None else 0.4
        sample_interval = float(parameters[4].valueAsText)

        if cell_size <= 0 or sample_interval <= 0:
            raise arcpy.ExecuteError("Cell size and sample interval must be greater than zero.")
        if arcpy.Describe(input_lines).shapeType != "Polyline":
            raise arcpy.ExecuteError("Input polyline must contain polyline features.")

        scratch_gdb = arcpy.env.scratchGDB
        dissolved_lines = arcpy.CreateUniqueName("dissolved_profile_lines", scratch_gdb)
        projected_lines = arcpy.CreateUniqueName("profile_lines_in_raster_crs", scratch_gdb)
        download_lines = arcpy.CreateUniqueName("profile_lines_epsg25832", scratch_gdb)
        downloaded_raster = None
        labels = None
        tin_license_out = False
        try:
            arcpy.AddMessage("Dissolving input polyline features...")
            arcpy.management.Dissolve(input_lines, dissolved_lines, multi_part="MULTI_PART")

            # Set coordinate system to UTM32 if undefined
            desc = arcpy.Describe(dissolved_lines)
            if desc.spatialReference.name == "Unknown":
                arcpy.management.DefineProjection(
                    dissolved_lines,
                    arcpy.SpatialReference(25832)  # ETRS89 / UTM zone 32N
                )

            if not surfaces:
                if not api_key:
                    raise arcpy.ExecuteError("A Datafordeler API key is required when no terrain is supplied.")
                # The WCS request is in EPSG:25832, so project the dissolved
                # geometry to that CRS first and read the extent from the result.
                download_sr = arcpy.SpatialReference(25832)
                arcpy.management.Project(dissolved_lines, download_lines, download_sr)
                line_extent = arcpy.Describe(download_lines).extent
                arcpy.AddMessage(
                    "Automatic WCS extent (EPSG:25832): X {} to {}; Y {} to {}".format(
                        line_extent.XMin, line_extent.XMax,
                        line_extent.YMin, line_extent.YMax
                    )
                )
                downloaded_raster = os.path.join(arcpy.env.scratchFolder, "profile_dhm_{}.tif".format(os.getpid()))
                surfaces = [self._download_terrain(line_extent, api_key, cell_size, downloaded_raster)]
                labels = ["dhm_terraen"]
            else:
                labels = self._make_labels(surfaces)

            # Spatial references of all surfaces
            surface_srs = []
            for surface, label in zip(surfaces, labels):
                sr = arcpy.Describe(surface).spatialReference
                if not sr or sr.name == "Unknown":
                    raise arcpy.ExecuteError("'{}' must have a known spatial reference.".format(label))
                surface_srs.append(sr)

            # Distances are measured in the first surface's coordinate system,
            # so all profiles share the same x-axis.
            ref_sr = surface_srs[0]
            arcpy.management.Project(dissolved_lines, projected_lines, ref_sr)
            samples = self._build_samples(projected_lines, ref_sr, sample_interval)
            if len(samples) < 2:
                raise arcpy.ExecuteError("The polyline is too short to sample.")

            # Check out 3D Analyst once, only if a TIN is involved.
            if any(self._is_tin(s) for s in surfaces):
                if arcpy.CheckExtension("3D") != "Available":
                    raise arcpy.ExecuteError("3D Analyst extension is required to sample a TIN but is not available.")
                arcpy.CheckOutExtension("3D")
                tin_license_out = True

            profiles = []  # (label, distances, elevations)
            for surface, label, sr in zip(surfaces, labels, surface_srs):
                arcpy.AddMessage("Sampling '{}' ({})...".format(
                    label, "TIN" if self._is_tin(surface) else "raster"))
                points = self._points_in_sr(samples, ref_sr, sr)
                values = self._sample_surface(surface, points, sr)
                distances = [s[0] for s, v in zip(samples, values) if v is not None]
                elevations = [v for v in values if v is not None]
                if len(distances) < 2:
                    arcpy.AddWarning("Fewer than two samples intersect valid cells in '{}'; "
                                     "it is left out of the plot.".format(label))
                    continue
                profiles.append((label, distances, elevations))

            if not profiles:
                raise arcpy.ExecuteError("No surface has two or more valid samples along the line. "
                                         "Check that the line overlaps the terrain.")

            import matplotlib
            matplotlib.use("TkAgg")
            import matplotlib.pyplot as plt
            arcpy.AddMessage("Opening longitudinal profile window...")
            figure, axis = plt.subplots(figsize=(12, 5), dpi=120)
            multiple = len(profiles) > 1
            for i, (label, distances, elevations) in enumerate(profiles):
                color = self.COLORS[i % len(self.COLORS)]
                axis.plot(distances, elevations, color=color, linewidth=1.5, label=label)
                if not multiple:
                    axis.fill_between(distances, elevations, min(elevations), color=color, alpha=0.15)
            axis.set_title("Longitudinal Terrain Profile" + ("s" if multiple else ""))
            axis.set_xlabel("Distance along line (m)")
            axis.set_ylabel("Terrain elevation")
            axis.grid(True, linestyle="--", alpha=0.45)
            if multiple:
                axis.legend(loc="best")
            figure.tight_layout()
            plt.show()
        except arcpy.ExecuteError:
            raise
        except Exception as exc:
            raise arcpy.ExecuteError(str(exc))
        finally:
            if tin_license_out:
                try:
                    arcpy.CheckInExtension("3D")
                except Exception:
                    pass
            for dataset in [dissolved_lines, download_lines, projected_lines, downloaded_raster]:
                try:
                    if dataset and arcpy.Exists(dataset):
                        arcpy.management.Delete(dataset)
                except Exception:
                    pass
        arcpy.AddMessage("Longitudinal profile window closed.")


class RetrieveMatrikeldata(object):
    DEFAULT_API_KEY = "ZXYNVWicLzaZJ0E4waJGI4FXSh4XiA5OSWJZgjhXXD6bIJDSx1dmFw5qqNZ0UdwE5PcML8lTNga6M7bmUjNBY6oUpWL64FXUR"
    WFS_URL = "https://wfs.datafordeler.dk/MATRIKLEN2/MatGaeldendeOgForeloebigWFS/1.0.0/WFS"
    TYPE_NAME = "mat:Jordstykke_Gaeldende"

    def __init__(self):
        self.label = "3) Retrieve Matrikeldata"
        self.description = "Downloads current cadastral parcels (mat:Jordstykke_Gaeldende) from Datafordeler WFS."
        self.canRunInBackground = True

    def getParameterInfo(self):
        extent = arcpy.Parameter(displayName="Extent", name="extent", datatype="GPExtent", parameterType="Required", direction="Input")
        extent.description = "Area to retrieve. It is transformed to EPSG:25832 when necessary."
        api_key = arcpy.Parameter(displayName="Datafordeler API key", name="api_key", datatype="GPString", parameterType="Required", direction="Input")
        api_key.value = os.environ.get("DATAFORDELER_API_KEY", self.DEFAULT_API_KEY)
        output_features = arcpy.Parameter(displayName="Output matrikel features", name="output_features", datatype="DEFeatureClass", parameterType="Required", direction="Output")
        output_features.description = "Output feature class containing the WFS parcels."
        return [extent, api_key, output_features]

    def isLicensed(self):
        return True

    def updateParameters(self, parameters):
        output_parameter = parameters[2]
        if not output_parameter.altered:
            try:
                default_gdb = arcpy.mp.ArcGISProject("CURRENT").defaultGeodatabase
            except Exception:
                default_gdb = arcpy.env.workspace
            if default_gdb and str(default_gdb).lower().endswith(".gdb"):
                output_parameter.value = os.path.join(default_gdb, "Jordstykke_Gaeldende")
        return

    def updateMessages(self, parameters):
        if not (parameters[1].valueAsText or "").strip():
            parameters[1].setErrorMessage("Enter a Datafordeler API key.")
        return

    @staticmethod
    def _project_extent(extent):
        target_sr = arcpy.SpatialReference(25832)
        source_sr = getattr(extent, "spatialReference", None)
        if source_sr and source_sr.factoryCode != 25832:
            return extent.projectAs(target_sr)
        if not source_sr or source_sr.name == "Unknown":
            arcpy.AddWarning("Input extent has no known spatial reference; it is assumed to be EPSG:25832.")
        return extent

    @staticmethod
    def _gml_feature_count(payload):
        """Count GML feature-member elements without relying on a namespace URI."""
        import xml.etree.ElementTree as ET
        try:
            root = ET.fromstring(payload)
        except ET.ParseError as exc:
            raise arcpy.ExecuteError("The WFS response is not valid XML/GML: {}".format(exc))
        return sum(1 for element in root.iter()
                   if element.tag.rsplit("}", 1)[-1] in ("member", "featureMember"))

    def execute(self, parameters, messages):
        extent = parameters[0].value
        api_key = (parameters[1].valueAsText or "").strip()
        output_features = parameters[2].valueAsText
        if extent is None or not api_key or not output_features:
            raise arcpy.ExecuteError("Extent, API key, and output feature class are required.")
        extent = self._project_extent(extent)
        xmin, ymin, xmax, ymax = map(float, (extent.XMin, extent.YMin, extent.XMax, extent.YMax))
        if xmax <= xmin or ymax <= ymin:
            raise arcpy.ExecuteError("The extent has zero or negative area.")

        page_size, start_index = 1000, 0
        temp_dir = tempfile.mkdtemp(prefix="matrikel_wfs_")
        gml_paths = []
        page_feature_classes = []
        try:
            arcpy.AddMessage("Retrieving current matrikeldata from Datafordeler WFS as GML/XML...")
            while True:
                # Datafordeler returns its default GML/XML representation.
                query = {
                    "apikey": api_key, "SERVICE": "WFS", "REQUEST": "GetFeature",
                    "VERSION": "2.0.0", "TYPENAMES": self.TYPE_NAME,
                    "STARTINDEX": str(start_index), "COUNT": str(page_size),
                    "SRSNAME": "urn:ogc:def:crs:EPSG::25832",
                    "BBOX": "{},{},{},{},urn:ogc:def:crs:EPSG::25832".format(xmin, ymin, xmax, ymax),
                }
                request_url = self.WFS_URL + "?" + urllib.parse.urlencode(query)
                arcpy.AddMessage("WFS request URL (page starting at {}):".format(start_index))
                arcpy.AddMessage(request_url)
                try:
                    request = urllib.request.Request(request_url, headers={"User-Agent": "ArcGIS-Pro-Datafordeler-Toolbox/1.0"})
                    with urllib.request.urlopen(request, timeout=300) as response:
                        payload = response.read()
                except urllib.error.HTTPError as exc:
                    detail = exc.read(2000).decode("utf-8", errors="replace")
                    raise arcpy.ExecuteError("Datafordeler HTTP error {}: {}\n{}".format(exc.code, exc.reason, detail))
                except urllib.error.URLError as exc:
                    raise arcpy.ExecuteError("Could not connect to Datafordeler: {}".format(exc.reason))
                if not payload:
                    raise arcpy.ExecuteError("The WFS service returned an empty response.")
                if b"ExceptionReport" in payload or b"ServiceException" in payload:
                    raise arcpy.ExecuteError("Datafordeler returned a WFS exception:\n" + payload[:2000].decode("utf-8", errors="replace"))

                feature_count = self._gml_feature_count(payload)
                if feature_count == 0:
                    break
                gml_path = os.path.join(temp_dir, "matrikel_{:06d}.gml".format(start_index))
                with open(gml_path, "wb") as gml_file:
                    gml_file.write(payload)
                gml_paths.append(gml_path)
                arcpy.AddMessage("Retrieved {} feature(s)...".format(start_index + feature_count))
                if feature_count < page_size:
                    break
                start_index += feature_count

            if not gml_paths:
                arcpy.AddWarning("No current cadastral parcels were found within the selected extent.")
                workspace, name = os.path.dirname(output_features), os.path.basename(output_features)
                if arcpy.Exists(output_features): arcpy.management.Delete(output_features)
                arcpy.management.CreateFeatureclass(workspace, name, "POLYGON", spatial_reference=arcpy.SpatialReference(25832))
            else:
                if arcpy.Exists(output_features): arcpy.management.Delete(output_features)
                # GML To Features is ArcGIS' native conversion for WFS default GML/XML output.
                arcpy.conversion.GMLToFeatures(gml_paths[0], output_features)
                for index, gml_path in enumerate(gml_paths[1:], 1):
                    page_fc = os.path.join(arcpy.env.scratchGDB, "matrikel_page_{}".format(index))
                    page_feature_classes.append(page_fc)
                    arcpy.conversion.GMLToFeatures(gml_path, page_fc)
                    arcpy.management.Append(page_fc, output_features, "NO_TEST")
        finally:
            for page_fc in page_feature_classes:
                try:
                    if arcpy.Exists(page_fc): arcpy.management.Delete(page_fc)
                except Exception: pass
            for path in gml_paths:
                try: os.remove(path)
                except OSError: pass
            try: os.rmdir(temp_dir)
            except OSError: pass

        arcpy.AddMessage("Matrikeldata retrieved successfully:")
        arcpy.AddMessage(output_features)
        arcpy.SetParameterAsText(2, output_features)
