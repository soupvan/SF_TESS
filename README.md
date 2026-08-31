# TESS M-Dwarf Flare and Rotation Analysis

Over the summer of 2026, I did an independent astronomy research project analyzing stellar flare activity and rotation in a sample of nearby M-dwarf stars using data from NASA's Transiting Exoplanet Survey Satellite (TESS).

Using Python, I wrote a pipeline that downloads and analyzes available TESS light curves for each star. It pulls observations from multiple TESS sectors through MAST and cleans each sector separately before combining the data. I also compared each sector's noise level against the star's other observations so I can exclude unusually noisy sectors before they impact anything.

The pipeline handles flares and rotation separately. For flares, it looks for short bursts in brightness, identifies individual flares, and uses the observation time to calculate a flare rate. If a star has enough flares, it also fits a power law to its flare frequency distribution. 

For rotation, it uses a Lomb-Scargle periodogram and bootstrap resampling to estimate the rotation period and its uncertainty. It also checks each TESS sector separately to see if they find the same period for it. If the sectors do not agree, the rotation period is marked as unconfirmed.

The final result produces a summary of each star's observation baseline, usable TESS sectors, flare count and flare rate, rotation period, confirmation status, and flare frequency distribution slope. I applied this to five well-known M dwarfs, including AD Leo, AU Mic, TRAPPIST-1, GJ 436, and Proxima Centauri, with the results all going into my final research paper on this project.
