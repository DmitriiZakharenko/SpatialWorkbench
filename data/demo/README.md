# Demo Datasets

This directory is used to cache demo datasets after first download.

## Available Demo Datasets

| Name | Technology | Species | Tissue | Spots | License | Source |
|------|-----------|---------|--------|-------|---------|--------|
| Mouse Brain (10x Visium) | 10x Visium V1 | *Mus musculus* | Brain (coronal) | ~3,000 | CC BY 4.0 | [10x Genomics](https://www.10xgenomics.com/datasets/adult-mouse-brain-section-1-coronal-1-standard-1-1-0) |
| Human Breast Cancer (10x Visium) | 10x Visium V1 | *Homo sapiens* | Invasive breast carcinoma | ~3,813 | CC BY 4.0 | [10x Genomics](https://www.10xgenomics.com/datasets/human-breast-cancer-ductal-carcinoma-in-situ-invasive-carcinoma-ffpe-1-standard-1-3-0) |

## Adding Custom Demo Data

Place your pre-processed `.rds` files here and register them in `R/config.R` under `APP_CONFIG$demo_datasets`.

```r
APP_CONFIG$demo_datasets$my_dataset <- list(
  label       = "My Custom Dataset",
  description = "Custom description",
  url         = file.path("data", "demo", "my_dataset.rds"),
  species     = "Homo sapiens",
  tissue      = "Tissue type",
  technology  = "Technology name",
  license     = "License"
)
```

## Publicly Available Benchmark Datasets

### 10x Visium
| Dataset | Size | URL |
|---------|------|-----|
| Adult Mouse Brain V1 | ~300 MB | https://www.10xgenomics.com/datasets/adult-mouse-brain |
| Human Lymph Node | ~500 MB | https://www.10xgenomics.com/datasets/human-lymph-node |
| Mouse Kidney | ~250 MB | https://www.10xgenomics.com/datasets/mouse-kidney |

### MERFISH (Allen Brain Atlas)
| Dataset | Size | URL |
|---------|------|-----|
| Mouse Brain (500 genes) | ~16 GB | https://alleninstitute.github.io/abc_atlas_access |

### Xenium
| Dataset | Species | URL |
|---------|---------|-----|
| Xenium Human Breast Cancer | *Homo sapiens* | https://www.10xgenomics.com/products/xenium-in-situ |

### SpatialData (OME-Zarr)
| Dataset | URL |
|---------|-----|
| Merfish mouse brain | https://spatialdata.scverse.org/en/latest/tutorials/notebooks/datasets/README.html |

## Licensing

All demo data downloaded through the application is subject to the respective dataset's license terms.
10x Genomics public datasets: Creative Commons Attribution 4.0 (CC BY 4.0).
Allen Brain Atlas: Creative Commons Attribution Non-Commercial (CC BY NC 4.0).
