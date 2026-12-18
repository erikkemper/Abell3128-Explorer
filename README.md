# Abell 3128 in depth

An interactive 3D view of the Nancy Grace Roman Space Telescope image of galaxy cluster Abell 3128.
Objects with measured distances are lifted out of the image and placed at their relative depths, so you can
tilt the picture and see foreground stars, cluster galaxies and background galaxies separate.

Open `index.html` through a web server (GitHub Pages works). It will not load by double-clicking the file,
because browsers block local file fetches.

## Controls
Drag to tilt, scroll or pinch to zoom, right-drag or shift-drag to pan, double-click to reset. Hover an object for its distance.

## Data and credits
- Image: NASA, STScI, Roman Space Telescope (https://science.nasa.gov/asset/roman/abell-3128/)
- Galaxy redshifts: NASA/IPAC Extragalactic Database (NED)
- Star distances: ESA Gaia DR3 parallaxes; Bailer-Jones et al. (2021) distance estimates
- Rendering: three.js r160 (MIT license)

Depth is on a compressed log scale. Galaxies without a redshift stay on a back plane at an assumed z = 0.5.

## Rebuilding the data
`pipeline/` holds the Python scripts that produced the textures and object list: Gaia star matching to pin the image to the sky (`detect.py`, `refine.py`, `affine.npy`), NED redshift download (`ned.sh`, `combine.py`), Gaia stars in the field (`gaia_in.py`), and the cutout/depth builder (`build.py <scale> <outdir>`). They expect the NASA image and catalog files in `dl/` and `data/` folders, which are not included here.
