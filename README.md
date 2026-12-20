# TESS M-Dwarf Flare and Rotation Analysis

Over the summer of 2026, I did an independent astronomy research project analyzing stellar flare activity and rotation in a sample of nearby M-dwarf stars using data from NASA's Transiting Exoplanet Survey Satellite (TESS).

Using Python, I wrote a pipeline that downloads and analyzes available TESS light curves for each star. It pulls observations from multiple TESS sectors through MAST and cleans each sector separately before combining the data. I also compared each sector's noise level against the star's other observations so I can exclude unusually noisy sectors before they impact anything.

The pipeline handles flares and rotation separately. For flares, it looks for short bursts in brightness, identifies individual flares, and uses the observation time to calculate a flare rate. If a star has enough flares, it also fits a power law to its flare frequency distribution. 

For rotation, it uses a Lomb-Scargle periodogram and bootstrap resampling to estimate the rotation period and its uncertainty. It also checks each TESS sector separately to see if they find the same period. If the sectors do not agree, the rotation period is marked as unconfirmed.

The final result produces a summary of each star's observation baseline, usable TESS sectors, flare count and flare rate, rotation period, confirmation status, and flare frequency distribution slope. I applied this to five well-known M dwarfs, including AD Leo, AU Mic, TRAPPIST-1, GJ 436, and Proxima Centauri, with the results all going into my final research paper on this project.

## Results

The pipeline found 262 flares in total: 148 from Proxima Centauri, 67 from AD Leo, 44 from AU Mic, 3 from TRAPPIST-1, and none from GJ 436.

I recovered the published rotation periods for AD Leo (2.22 days) and AU Mic (4.86 days). The first fit for AD Leo gave 12.24 days, but the sector check showed that it was an alias from the gaps between sectors. I couldn't confirm a period for TRAPPIST-1, GJ 436, or Proxima Centauri with the data I had.

The flare frequency slopes were 2.41 for AD Leo, 2.19 for Proxima Centauri, and 1.78 for AU Mic. My full paper is in this repository and goes over the methods, results, and limitations in more detail.

## Running the code
```
pip install lightkurve astropy numpy pandas matplotlib
python sf_tess.py
```

The plots and CSVs save to a folder called outputs.
