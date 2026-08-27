# TESS M-Dwarf Flare and Rotation Analysis
Over the summer of 2026, I did an independent astronomy research project analyzing stellar flare activity in nearby M-dwarf stars using TESS data. 

With Python, I wrote code that downloads and analyzes TESS light curve data for nearby M-dwarf flare stars to study their flare activity and rotation. It pulls all the available TESS sectors for a star from MAST, flattens each sector separately to remove long-term trends, and masks out cadences that got messed up by scattered light.

I also added a step that checks each sector's noise level against the median for the star. If a sector is way noisier than the rest, it gets automatically excluded, and if it's borderline, it just gets flagged for me to look at manually instead of trusting it blindly.

Once the data is cleaned, it finds individual flare events and calculates a flare rate per day based on the actual observed time, then fits a power law to the flare frequency distribution.

It also runs a periodogram to search for the star's rotation period and bootstraps the uncertainty on that. But instead of just trusting the first result, it re-runs the period search separately on each sector and checks if they agree. If they don't, it marks the period as unconfirmed, which is what happened sad face.

Everything ends up in a summary table with baseline length, flare count and rate, rotation period, whether it was confirmed, and the flare distribution slope, all of which goes into my final research paper on this project, found below:

Research paper:
Still writing it!
