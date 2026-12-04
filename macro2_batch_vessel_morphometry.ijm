// ============================================================
// macro2_batch_vessel_morphometry.ijm
// Batch segmentation and morphometry of bulbar conjunctival vessels
// on slit-lamp photographs (Fiji / ImageJ 1.54p).
//
// Input : folder with image-ROI pairs (<name>.tif + <name>.roi), created with
//         macro1_save_image_roi.ijm.
// Output: Resultados_Vasculares.csv (ROI area, VD, VLD, FD), Parametros_QC.csv,
//         and <name>_binary.tif, _skeleton.tif, _pre.tif, _overlay.jpg per image.
//
// Pipeline:
//  1) Green channel -> CLAHE -> Gaussian blur.
//  2) Illumination correction: rolling-ball background; image = ln(background/pixel),
//     so vessels take positive values.
//  3) Local noise map: in areas noisier than the ROI median, the response is attenuated
//     by W = min(1, (Nref/N)^RUIDO_EXP).
//  4) Multiscale Tubeness (sigma 1, 1.5, 2.5, 4 px). Tubeness returns |lambda2| without
//     sigma^2 normalization, so each scale is divided by its 75th percentile inside the
//     ROI before taking the maximum across scales.
//  5) Hysteresis: seeds (response >= Z_ALTO, inside the ROI) grow into 8-connected pixels
//     with response >= Z_BAJO; both must reach the contrast floor MIN_LOGDEPTH.
//  6) Object filter: keep objects >= MIN_GRANDE_PX, or >= MIN_OBJ_PX and elongated
//     (circularity <= CIRC_MAX).
//  7) Caliber recovery: growth from the detected vessel into pixels with
//     ln-ratio >= CAL_FRAC * local vessel maximum (similar to full width at half maximum).
//  8) VD and VLD inside the ROI; fractal dimension by box counting on the mask
//     cleared outside the ROI.
// The column Umbral_usado of Parametros_QC.csv stores the parameters and internal values
// used for each image (separated by ';').
// Dependencies: Tubeness plugin (Fiji core).
// Parameters were tuned on several images of different eyes during development and then
// kept fixed for all images of the study.
// ============================================================

// ------------------------------------------------------------
// GLOBAL SETTINGS
// ------------------------------------------------------------

var outputDir = "";
var umbralUsado = "";
var FRACTAL_BOXES = "2,3,4,6,8,12,16,32,64";   // box sizes (px) for box counting

var METODO = "M7_multiescala_histeresis_calibre";

// --- Preprocessing ---
var CLAHE_BLOCK  = 127;
var CLAHE_BINS   = 256;
var CLAHE_SLOPE  = 2.0;    // 1.0 = no CLAHE
var BLUR_SIGMA   = 1.0;
var BG_RADIUS    = 50;
// --- Detection ---
var SIGMAS         = "1.0,1.5,2.5,4.0";  // Tubeness scales (px)
var PERCENTIL_NORM = 75;     // percentile used to normalize each scale (ROI background)
var Z_ALTO         = 3.5;    // seed threshold (units of P75). Lower = more sensitive
var Z_BAJO         = 2.0;    // growth threshold. Lower = longer vessels and more false positives
// --- Noise ---
var RUIDO_HP       = 2.0;    // sigma of the high-pass filter used to estimate fine noise
var RUIDO_VENTANA  = 30;     // sigma of the local window of the noise map
var RUIDO_EXP      = 0.75;   // 0 = no attenuation; 1 = full attenuation
var MIN_LOGDEPTH   = 0.04;   // contrast floor in ln-ratio units
// --- Objects ---
var MIN_OBJ_PX     = 60;
var MIN_GRANDE_PX  = 300;
var CIRC_MAX       = 0.35;
// --- Caliber ---
var CAL_FRAC       = 0.5;    // 0 = caliber recovery off
var CAL_RADIO      = 6;      // radius for the local vessel maximum (px)
var CAL_ITER       = 4;      // maximum growth in px per side
// --- Debugging ---
var DEBUG          = false;  // true: saves intermediate maps in <output>/debug/
var UMBRAL_FIJO    = 0;      // not used; kept for compatibility

function verificarDependencias() {
    List.setCommands;
    if (List.get("Tubeness") == "")
        exit("Falta el plugin 'Tubeness'. En Fiji: Plugins > Analyze > Tubeness. Si no aparece: Help > Update... > Manage update sites y activar 'Fiji' (core) / 'ImageScience'; reiniciar.");
}

// ===================== MAIN PROGRAM =====================
verificarDependencias();

// Explicit polarity convention: vessel = 255 on 0, normal LUT
setOption("BlackBackground", true);
run("Colors...", "foreground=white background=black selection=yellow");

inputDir  = getDirectory("Selecciona carpeta de ENTRADA (.tif + .roi)");
outputDir = getDirectory("Selecciona carpeta de SALIDA");

csvPath = outputDir + "Resultados_Vasculares.csv";
qcPath  = outputDir + "Parametros_QC.csv";
if (!File.exists(csvPath)) File.append("Imagen,ROI_Area_px2,VD_pct,VLD_pct,Fractal_D", csvPath);
if (!File.exists(qcPath))  File.append("Imagen,Metodo,Umbral_usado,Pct_ROI_G_menor60,Pct_ROI_G_mayor250,Pct_mascara_fuera_ROI_eliminada", qcPath);

list    = getFileList(inputDir);
tifList = newArray(0);
for (i = 0; i < list.length; i++) {
    low = toLowerCase(list[i]);
    if (endsWith(low, ".tif") || endsWith(low, ".tiff"))
        tifList = Array.concat(tifList, list[i]);
}
if (tifList.length == 0)
    exit("No se encontraron archivos .tif en la carpeta.");

setBatchMode(true);

for (i = 0; i < tifList.length; i++) {

    filename = tifList[i];
    dotIndex = lastIndexOf(filename, ".");
    basename = substring(filename, 0, dotIndex);
    roiFile  = inputDir + basename + ".roi";

    if (!File.exists(roiFile)) {
        print("SIN ROI - omitido: " + basename);
        continue;
    }

    // ---------- Open image (the original is never modified or saved) ----------
    open(inputDir + filename);
    origID = getImageID();
    run("Set Scale...", "distance=0 known=0 pixel=1 unit=pixel");

    roiManager("reset");
    roiManager("Open", roiFile);
    roiManager("Select", 0);
    getStatistics(roiArea);          // ROI area in px2
    run("Select None");

    // ---------- 8-bit working copy (green channel if the image is RGB) ----------
    workID = prepGreen(origID);

    // Exposure QC inside the ROI (working channel, before filtering)
    selectImage(workID);
    roiManager("Select", 0);
    getStatistics(areaQC, meanQC, minQC, maxQC, stdQC, histQC);
    totQC = 0; osc = 0; sat = 0;
    for (j = 0; j < 256; j++) {
        totQC += histQC[j];
        if (j < 60)   osc += histQC[j];
        if (j >= 250) sat += histQC[j];
    }
    pctOsc = 100 * osc / totQC;
    pctSat = 100 * sat / totQC;
    run("Select None");

    // ---------- SEGMENTATION ----------
    maskID = segmentar(workID, basename);   // 255 = vessel, 0 = background, full image
    cerrar(workID);

    // ---------- VD (mask cleared outside the ROI) ----------
    selectImage(maskID);
    getRawStatistics(nTot, meanTot);
    vesselTot = round(meanTot / 255 * nTot);

    run("Duplicate...", "title=bin_roi");
    binID = getImageID();
    roiManager("Select", 0);
    run("Clear Outside");            // background = black (see run Colors) -> 0
    run("Select None");
    getRawStatistics(nPixels, mean, min, max, std, histogram);
    vesselArea = histogram[255];
    VD = (vesselArea / roiArea) * 100;
    pctFuera = 0;
    if (vesselTot > 0) pctFuera = 100 * (vesselTot - vesselArea) / vesselTot;
    cerrar(maskID);

    // ---------- Quality control overlay ----------
    guardarOverlay(origID, binID, outputDir + basename + "_overlay.jpg");

    // ---------- VLD ----------
    selectImage(binID);
    run("Duplicate...", "title=bin_vld");
    skelID = getImageID();
    run("Skeletonize");
    getRawStatistics(nPixels, mean, min, max, std, histogram);
    skelArea = histogram[255];
    VLD = (skelArea / roiArea) * 100;
    saveAs("Tiff", outputDir + basename + "_skeleton.tif");
    close();

    // ---------- Fractal box count (on the mask already cleared outside the ROI) ----------
    selectImage(binID);
    run("Fractal Box Count...", "box=" + FRACTAL_BOXES + " black");
    D = getResult("D", nResults - 1);
    run("Clear Results");
    selectImage(binID);
    saveAs("Tiff", outputDir + basename + "_binary.tif");
    close();

    // ---------- Write CSV ----------
    fila = basename + "," +
           d2s(roiArea, 4) + "," +
           d2s(VD, 4) + "," +
           d2s(VLD, 4) + "," +
           d2s(D, 6);
    File.append(fila, csvPath);
    File.append(basename + "," + METODO + "," + umbralUsado + "," +
                d2s(pctOsc, 2) + "," + d2s(pctSat, 2) + "," + d2s(pctFuera, 2), qcPath);

    print("OK: " + basename + " [" + METODO + "] umbral=" + umbralUsado +
          " | VD=" + d2s(VD, 2) + "% VLD=" + d2s(VLD, 2) + "% D=" + d2s(D, 4));
    if (VD > 30) print("   AVISO: VD > 30% -> revisar _overlay.jpg (posible segmentacion de textura/sombra)");

    cerrar(origID);
    roiManager("reset");
    run("Clear Results");
    resetThreshold();
}

setBatchMode(false);
print("Batch completo (" + METODO + "). Resultados en: " + csvPath);

// ===================== HELPER FUNCTIONS =====================
function cerrar(id) {
    if (isOpen(id)) { selectImage(id); close(); }
}

// Returns the ID of an 8-bit copy: green channel if RGB (highest hemoglobin absorption)
function prepGreen(origID) {
    selectImage(origID);
    run("Select None");
    if (bitDepth() == 24) {
        run("Duplicate...", "title=tmp_rgb");
        run("Split Channels");
        selectImage("tmp_rgb (red)");  close();
        selectImage("tmp_rgb (blue)"); close();
        selectImage("tmp_rgb (green)");
        rename("work");
    } else {
        print("AVISO: la imagen no es RGB; se usa 8-bit (sin canal verde): " + getTitle());
        run("Duplicate...", "title=work");
        run("8-bit");
    }
    return getImageID();
}

// Size filter; ensures polarity 255 = object. Returns the ID of the clean mask
function limpiarObjetos(id) {
    selectImage(id);
    rename("mask_tmp");
    resetThreshold();
    getRawStatistics(n0, mean0);
    frac0 = mean0 / 255;
    run("Analyze Particles...", "size=" + MIN_OBJ_PX + "-Infinity pixel show=Masks");
    if (!isOpen("Mask of mask_tmp")) exit("Analyze Particles no genero 'Mask of mask_tmp'.");
    selectImage("Mask of mask_tmp");
    newID = getImageID();
    if (is("Inverting LUT")) run("Invert LUT");   // LUT only; raw values do not change
    getRawStatistics(n1, mean1);
    if (mean1 / 255 > frac0 + 0.0005) {
        print("AVISO: polaridad invertida tras Analyze Particles; se corrige.");
        run("Invert");
    }
    cerrar(id);
    selectImage(newID);
    rename("mask_clean");
    return newID;
}

// RGB overlay: mask contour (cyan) and ROI (green) over the original photograph
function guardarOverlay(origID, binID, path) {
    selectImage(origID);
    run("Select None");
    run("Duplicate...", "title=ov_tmp");
    if (bitDepth() != 24) run("RGB Color");
    ovID = getImageID();
    selectImage(binID);
    run("Select None");
    setThreshold(255, 255);
    run("Create Selection");
    hayObj = (selectionType() >= 0);
    run("Select None");              // keeps the selection as "previous" for Restore Selection
    resetThreshold();
    selectImage(ovID);
    run("Line Width...", "line=2");
    if (hayObj) {
        run("Restore Selection");
        setForegroundColor(0, 255, 255);
        run("Draw", "slice");
        run("Select None");
    }
    roiManager("Select", 0);
    setForegroundColor(0, 255, 0);
    run("Line Width...", "line=6");
    run("Draw", "slice");
    run("Select None");
    saveAs("Jpeg", path);
    close();
    run("Line Width...", "line=1");
}


// ===================== SEGMENTATION =====================

// Percentile q (0-100) of a 32-bit image inside ROI 0
function percentilROI(id, q) {
    selectImage(id);
    roiManager("Select", 0);
    getStatistics(a, m, mn, mx);
    nb = 10000;
    if (mx <= mn) { run("Select None"); return mx; }
    getHistogram(vals, cnts, nb, mn, mx);
    run("Select None");
    tot = 0;
    for (k = 0; k < nb; k++) tot += cnts[k];
    acum = 0; objetivo = tot * q / 100;
    for (k = 0; k < nb; k++) {
        acum += cnts[k];
        if (acum >= objetivo) return vals[k] + (mx - mn) / nb;   // upper limit of the bin
    }
    return mx;
}

function medianaROI(id) {
    selectImage(id);
    roiManager("Select", 0);
    List.setMeasurements;
    med = List.getValue("Median");
    run("Select None");
    return med;
}

// 8-bit mask (255) from a 32-bit image: pixels >= t
function mascaraDesde(id, t, titulo) {
    selectImage(id);
    run("Select None");
    run("Duplicate...", "title=" + titulo);
    setThreshold(t, 1000000000);
    run("Convert to Mask");
    resetThreshold();
    return getImageID();
}

// Analyze Particles -> mask (255 = object), with polarity check
function particulas(id, opciones) {
    selectImage(id);
    run("Select None");
    resetThreshold();
    t = getTitle();
    getRawStatistics(n0, mean0);
    frac0 = mean0 / 255;
    run("Analyze Particles...", opciones + " pixel show=Masks");
    if (!isOpen("Mask of " + t)) exit("Analyze Particles no genero 'Mask of " + t + "'.");
    selectImage("Mask of " + t);
    nid = getImageID();
    if (is("Inverting LUT")) run("Invert LUT");
    getRawStatistics(n1, mean1);
    if (mean1 / 255 > frac0 + 0.0005) {
        print("AVISO: polaridad invertida tras Analyze Particles; se corrige.");
        run("Invert");
    }
    return nid;
}

function guardarDebug(id, nombre) {
    if (!DEBUG) return;
    dbg = outputDir + "debug" + File.separator;
    if (!File.exists(dbg)) File.makeDirectory(dbg);
    selectImage(id);
    run("Duplicate...", "title=dbg_tmp");
    saveAs("Tiff", dbg + nombre + ".tif");
    close();
}

function segmentar(workID, basename) {
    // ---------- 1. Preprocessing ----------
    selectImage(workID);
    run("Select None");
    if (CLAHE_SLOPE > 1)
        run("Enhance Local Contrast (CLAHE)", "blocksize=" + CLAHE_BLOCK + " histogram=" + CLAHE_BINS + " maximum=" + CLAHE_SLOPE + " mask=*None*");
    if (BLUR_SIGMA > 0) run("Gaussian Blur...", "sigma=" + BLUR_SIGMA);
    gID = getImageID();

    run("Duplicate...", "title=bg_tmp");
    run("Subtract Background...", "rolling=" + BG_RADIUS + " light create");
    bgID = getImageID();

    selectImage(gID);  run("32-bit"); run("Add...", "value=1");
    selectImage(bgID); run("32-bit"); run("Add...", "value=1");
    imageCalculator("Divide create 32-bit", gID, bgID);
    relID = getImageID();
    rename("rel");
    run("Log");
    run("Multiply...", "value=-1");              // vessel = positive: ln(background/pixel)
    cerrar(gID); cerrar(bgID);

    // ---------- 2. Local noise map and weight W ----------
    selectImage(relID);
    run("Duplicate...", "title=sm_tmp");
    smID = getImageID();
    run("Gaussian Blur...", "sigma=" + RUIDO_HP);
    imageCalculator("Subtract create 32-bit", relID, smID);
    hpID = getImageID();
    cerrar(smID);
    selectImage(hpID);
    run("Square");
    run("Gaussian Blur...", "sigma=" + RUIDO_VENTANA);
    run("Square Root");                          // N = local SD of fine noise
    rename("ruido_N");
    nID = hpID;
    Nref = medianaROI(nID);
    if (Nref <= 0) exit("Mapa de ruido invalido (Nref<=0): " + basename);
    guardarDebug(nID, basename + "_ruidoN");
    selectImage(nID);
    run("Duplicate...", "title=peso_W");
    wID = getImageID();
    if (RUIDO_EXP > 0)
        run("Macro...", "code=[v = minOf(1, pow(" + d2s(Nref, 9) + " / maxOf(v, 1e-12), " + RUIDO_EXP + "));]");
    else
        run("Set...", "value=1");
    cerrar(nID);
    selectImage(wID);
    roiManager("Select", 0);
    getStatistics(aW, meanW);
    run("Select None");

    // ---------- 3. Normalized multiscale Tubeness ----------
    sig = split(SIGMAS, ",");
    vID = 0;
    p75txt = "";
    for (s = 0; s < sig.length; s++) {
        selectImage(relID);
        run("Select None");
        run("Duplicate...", "title=tb_in");
        inID = getImageID();
        run("Tubeness", "sigma=" + sig[s] + " use");
        tbID = getImageID();
        if (tbID == inID || bitDepth() != 32) exit("Tubeness no devolvio una imagen nueva de 32-bit.");
        cerrar(inID);
        p = percentilROI(tbID, PERCENTIL_NORM);
        if (p <= 0) exit("Percentil de Tubeness <= 0 (sigma=" + sig[s] + "): " + basename);
        selectImage(tbID);
        run("Divide...", "value=" + d2s(p, 12));
        p75txt = p75txt + d2s(p, 6);
        if (s < sig.length - 1) p75txt = p75txt + "/";
        if (vID == 0) { vID = tbID; selectImage(vID); rename("V"); }
        else { imageCalculator("Max", vID, tbID); cerrar(tbID); }
    }
    imageCalculator("Multiply", vID, wID);       // V = max_s(T_s/P75_s) * W
    guardarDebug(vID, basename + "_respuestaV");
    guardarDebug(wID, basename + "_pesoW");
    cerrar(wID);

    // ---------- 4. Hysteresis ----------
    seedID = mascaraDesde(vID, Z_ALTO, "semillas");
    selectImage(seedID);
    roiManager("Select", 0);
    run("Clear Outside");                        // seeds only inside the ROI
    run("Select None");

    weakID = mascaraDesde(vID, Z_BAJO, "debil");
    flID = mascaraDesde(relID, MIN_LOGDEPTH, "piso");
    imageCalculator("AND", weakID, flID);
    cerrar(flID);
    cerrar(vID);
    selectImage(weakID);
    roiManager("Select", 0);
    run("Clear Outside");                        // growth does not leave the ROI either
    run("Select None");
    imageCalculator("AND", seedID, weakID);      // each seed also meets the contrast floor

    selectImage(seedID);
    run("Clear Results");
    run("Analyze Particles...", "size=0-Infinity pixel display clear record");
    nSem = nResults;
    xs = newArray(nSem); ys = newArray(nSem);
    for (k = 0; k < nSem; k++) { xs[k] = getResult("XStart", k); ys[k] = getResult("YStart", k); }
    run("Clear Results");
    cerrar(seedID);

    selectImage(weakID);
    run("Select None");
    setColor(128);
    nUsadas = 0;
    for (k = 0; k < nSem; k++) {
        if (getPixel(xs[k], ys[k]) == 255) { floodFill(xs[k], ys[k], "8-connected"); nUsadas++; }
    }
    setThreshold(128, 128);
    run("Convert to Mask");                      // 255 = component connected to a seed
    resetThreshold();
    coreID = getImageID();
    rename("nucleo");
    // weakID was converted in place (coreID == weakID)

    // ---------- 5. Object filter ----------
    aID = particulas(coreID, "size=" + MIN_GRANDE_PX + "-Infinity");
    selectImage(aID); rename("obj_grandes");
    bID = particulas(coreID, "size=" + MIN_OBJ_PX + "-Infinity circularity=0.00-" + CIRC_MAX);
    imageCalculator("OR", aID, bID);
    cerrar(bID);
    cerrar(coreID);
    coreID = aID;
    selectImage(coreID); rename("nucleo_filtrado");

    // ---------- 6. Caliber recovery (local half maximum) ----------
    if (CAL_FRAC > 0 && CAL_ITER > 0) {
        selectImage(coreID);
        run("Duplicate...", "title=core32");
        c32 = getImageID();
        run("32-bit"); run("Divide...", "value=255");
        imageCalculator("Multiply create 32-bit", relID, c32);
        cenID = getImageID();
        cerrar(c32);
        run("Maximum...", "radius=" + CAL_RADIO);   // maximum ln-ratio of the nearby vessel
        run("Multiply...", "value=" + CAL_FRAC);
        imageCalculator("Subtract create 32-bit", relID, cenID);
        difID = getImageID();
        cerrar(cenID);
        candID = mascaraDesde(difID, 0, "cand");
        cerrar(difID);
        flID = mascaraDesde(relID, MIN_LOGDEPTH, "piso2");
        imageCalculator("AND", candID, flID);
        cerrar(flID);
        imageCalculator("OR", candID, coreID);      // allowed = candidate or core
        selectImage(coreID);
        run("Duplicate...", "title=crece");
        mID = getImageID();
        for (it = 0; it < CAL_ITER; it++) {
            selectImage(mID);
            run("Maximum...", "radius=1");          // 3x3 dilation
            imageCalculator("AND", mID, candID);
        }
        cerrar(candID);
        cerrar(coreID);
        coreID = mID;
    }
    selectImage(coreID);
    rename("mask_clean");
    maskID = coreID;

    umbralUsado = "zAlto=" + Z_ALTO + ";zBajo=" + Z_BAJO + ";sig=" + replace(SIGMAS, ",", "/") +
                  ";P" + PERCENTIL_NORM + "=" + p75txt + ";Nref=" + d2s(Nref, 6) + ";Wmedio=" + d2s(meanW, 3) +
                  ";ruidoExp=" + RUIDO_EXP + ";logdepth>=" + MIN_LOGDEPTH + ";circ<=" + CIRC_MAX +
                  ";calFrac=" + CAL_FRAC + ";semillas=" + nUsadas + "/" + nSem + ";clahe=" + CLAHE_SLOPE;

    // ---------- Intermediate image ----------
    selectImage(relID);
    setMinAndMax(0, 0.4);
    run("8-bit");
    saveAs("Tiff", outputDir + basename + "_pre.tif");
    close();
    return maskID;
}
