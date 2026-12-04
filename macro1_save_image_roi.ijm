// ============================================================
// macro1_save_image_roi.ijm
// Saves the open image as <name>.tif and the active ROI as <name>.roi
// (same base name) in the selected output folder. These pairs are the
// input of macro2_batch_vessel_morphometry.ijm.
// Use: draw the polygon ROI on the inferior gaze image, then run this macro.
// Suggested shortcut: F1 (Plugins > Macros > Install...).
// ============================================================
if (nImages == 0) exit("Error: No hay imagen abierta.");
if (selectionType() == -1) exit("Error: No hay ROI activo.");
// 1. Image name
title = getTitle();
basename = File.getNameWithoutExtension(title);
// 2. Output folder
outDir = getDirectory("Selecciona carpeta de salida");
// 3. Save image as .tif
savePath = outDir + basename + ".tif";
saveAs("Tiff", savePath);
// 4. Save ROI
roiPath = outDir + basename + ".roi";
if (roiManager("count") > 0) roiManager("reset"); // clear previous ROI Manager content
roiManager("Add");
roiManager("Select", 0);
roiManager("Save", roiPath);
print("=== Procesado exitoso: " + basename + " ===");
