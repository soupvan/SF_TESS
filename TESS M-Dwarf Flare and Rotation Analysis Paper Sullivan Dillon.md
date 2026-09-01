Flares and Rotation in Five Nearby M Dwarfs: A TESS Photometric Survey
Sullivan Dillon
Second Year Astronomy Major
University of Maryland

Abstract
	M dwarfs are the most common stars in the Milky Way galaxy, and they're also the easiest stars to find small, potentially habitable planets around [1]. The problem is that they're magnetically active. Frequent flares and star spots mess with transmission spectroscopy astronomers use to study those planets' atmospheres. For this project I wrote a Python pipeline that downloads TESS 2-minute photometry, flags flares as points that spike above the noise, measures rotation periods with a Lomb-Scargle periodogram, and fits a power law to each star's flare frequency distribution (FFD). I ran it on five well known M dwarfs: AD Leo, AU Mic, TRAPPIST-1, GJ 436, and Proxima Centauri. I recovered previously published rotation periods for AD Leo (2.22 ± 0.01 d) [7] and AU Mic (4.86 ± 0.02 d) [8] after the pipeline caught and fixed an issue in the multi-sector period fit, but I couldn't confirm a period for TRAPPIST-1, GJ 436, or Proxima Centauri with the data I had. The flare power law gave me a range from 1.78 ± 0.03 (AU Mic) to 2.41 ± 0.02 (AD Leo), which lines up reasonably well with the ? close to 2 that shows up over and over in preexisting data on the M dwarfs, including the recent 15 pc TESS survey by Capistrant & Dittmann (2026) [3]. Doing this is important because measuring M-dwarf activity helps us see which stars are reliable targets for transmission spectroscopy and reduces the chance of mistaking stellar flares and spots for exoplanet atmospheric signals.

1. Introduction
	About 70% of stars in the Milky Way are M dwarfs [1], and they're the preferred targets for finding small rocky exoplanets. Their small radii make transits deep and easy to spot, and their low masses make radial velocity signals bigger [3]. The catch is that the same things that make these stars small and common also make them magnetically active [2]. Flares happen when a star's twisted magnetic field lines snap and reconnect, dumping energy out explosively, and they can leave fake signals in a transmission spectrum. Over a planet's lifetime, that kind of radiation can also strip away or chemically mess up its atmosphere [2].

	Flares tend to follow a pretty consistent power law: the number of flares above some energy E falls off as N(>E) ? E^(1-?), and studies using both Kepler and TESS keep landing on ? around 2 for essentially every kind of star, M dwarfs included [3]. Flare activity is also tied to rotation, since faster spinning, younger stars tend to flare more, so measuring both the rotation period and the flare rate from the same light curve gives a more complete picture of how active a star is.
	I built a pipeline to do both of those things for a small sample of M dwarfs, several of which host planets that have already been studied in some depth. Those stars being AU Mic, the very active AD Leo, the TRAPPIST-1 system, GJ 436, and our closest stellar neighbor, Proxima Centauri.

2. Data and Methods
	For each target, I searched MAST for TESS 2-minute SPOC light curves and only fell back to TESS-SPOC or QLP photometry if no SPOC data existed for that star. Each sector got cleaned on its own, I removed NaNs, normalized the flux, and sigma clipped outliers at 6? before flattening with a moving median type of filter. Every sector actually got flattened twice using the same time grid, once with a short 0.5-day window so flares, which only last minutes to hours [4], don't get smoothed away, and once with a wider window set to three times my max rotation search period so that slower brightness changes survive the flatten instead of getting ruled out. Any sector whose noise was a clear outlier compared to the rest of that star's sectors got dropped before stitching, since one bad sector can otherwise throw off the whole flare detection step.

2.1 Flare detection
	Using the short window flattened flux, I flagged any point more than 4? above the median as a flare candidate, grouped candidates within 10 minutes of each other into one event, and threw out groups with fewer than 2 points since those are probably just noise. This is basically the same outlier heuristic that packages like AltaiPony use for TESS flare searches [5].

2.2 Rotation periods
	I ran a Lomb-Scargle periodogram on the non-flare, wide window flattened flux, with flare rise/decay windows and any leftover 3? outliers masked out, over a default search range of 0.5 to 15 days. This was widened for GJ 436 (25 to 60 d) and Proxima Centauri (20 to 120 d) to bracket their already published, longer rotation periods. Error bars came from 50 bootstrap resamples of the light curve.
	Multi sector TESS light curves have a well-known failure mode where gaps between sectors create a "window function" that can trick the periodogram into locking onto an alias instead of the real period [6]. To achieve that, I also ran an independent periodogram on each kept sector by itself. If at least two sectors agreed on a period (within 25%) that was significant, I treated that as a real signal and swapped it in for the multi-sector result if the two disagreed. If fewer than two sectors gave independent matching detections, I flagged it as unconfirmed instead of reporting it like it was a real confirmation.

2.3 Flare Energies and the FFD
	For stars with a known luminosity, I turned each flare's excess flux, integrated over its duration and multiplied by L_star, into rough bolometric energy in erg. Then I fit a power law to each star's total flare frequency distribution, plotting N(>E) against E in log-log space and fitting a straight line, if there were at least 5 flares with valid energies there.












3. Results
Table 1. Summary of the sample

STARBASELINE (D)SECTORS KEPTFLARESFLARE RATE (D?¹)ROTATION PERIOD (D)CONFI-RMED?FFD ?AD LEO74.03/4670.905 ± 0.1112.218 ± 0.006Yes (per-sector)2.41 ± 0.02AU MIC75.63/3440.582 ± 0.0884.864 ± 0.024Yes (stitched)1.78 ± 0.03TRAPPIST-123.81/130.126 ± 0.0733.508 ± 0.390Non/a (< 5 flares)GJ 43650.72/200.000 ± 0.02025.03 ± 8.99Non/a (0 flares)PROXIMA CEN177.17/81480.836 ± 0.06920.59 ± 12.34No2.19 ± 0.03


Figure 1. Flare rate plotted against rotation period for all five stars. The markers filled with tight error bars (AD Leo, AU Mic) are the ones where independent sectors agreed on a rotation period. The other three are shown with their much bigger, unconfirmed error bars.

3.1 AD Leo
	AD Leo is one of the most active flare stars nearby, and the pipeline picked up 67 flare events over 74 observed days, a rate of about 0.9 flares a day. One sector, 46, got tossed out entirely for being way too noisy before any flare search happened.
	The naive multi-sector periodogram locked onto a 12.24-day period with basically zero bootstrap error, this seemed unusual since a real signal usually isn't that sharp. My per-sector check caught the issue though. Two of the three kept sectors independently agreed on a much shorter period near 2.22 days (Figure 3), while the third sector's independent peak was way off from that and got treated as an outlier. So, I reported the independently confirmed 2.218 ± 0.006-day period instead of the stitched result, and that number matches published rotation periods for AD Leo well [7].


Figure 2. Cleaned flare window flattened TESS light curve of AD Leo across the three kept sectors. 


Figure 3. Lomb-Scargle periodogram of the stitched AD Leo light curve. The tall peak nearly 12.2 days is really a sector-gap alias, and the true 2.2 day rotation signal is the smaller peak closer to the left edge of the plot.

	The AD Leo FFD (Figure 4) fits a power law with ? = 2.41 ± 0.02, which is steeper than the ? ? 2 that other models predict, and steeper than most values in Capistrant & Dittmann (2026)'s [3] combined sample. That's probably not a mistake on my end though I hope. AD Leo is specifically called out in that paper as one of the few stars whose FFD is better fit by a broken power law, shallow at low energy and much steeper at high energy. My single power law fit is averaging over that break, which would naturally push my fitted ? a bit high for this.


Figure 4. Flare frequency distribution for AD Leo with the fitted power law overlaid.

3.2 AU Mic
	AU Mic is a young, pre-main-sequence M dwarf known for big rotational spot modulation [8]. The multi-sector periodogram has a sharp peak at 4.864 ± 0.024 days (Figure 6), confirmed independently by two of the three sectors. That's a good match to AU Mic's well established ~4.85 day rotation period from Gilbert, Emily A, et al. (2021) [8].

	I found 44 flares over 75.6 observed days, a rate of 0.58 a day, lower than AD Leo but still quite a lot. The fitted FFD power law index, ? = 1.78 ± 0.03 (Figure 5), sits toward the low end of the typical M dwarf range. Like AD Leo, AU Mic has been noted before to show some broken power law behavior in its FFD [8], so this shallower fit lines up fine with what's already expected for this star rather than pointing to a problem with my methodology.


Figure 5. Flare frequency distribution for AU Mic.

Figure 6. Lomb-Scargle periodogram of AU Mic, showing a peak at ~4.86 days.

3.3 TRAPPIST-1
	I only had one, short TESS sector for TRAPPIST-1, and only found 3 flares in it. That's far too few to fit an FFD, and too few to confirm a rotation period since my method needs agreement between at least two independent sectors. The tentative period from that one sector, 3.51 ± 0.39 days, is roughly in line with TRAPPIST-1's previously reported rotation period [9], but I can't call it confirmed in good faith.
	TRAPPIST-1 is a faint target, TESS magnitude 13.85, so its light curve is noisy (Figure 7). Capistrant & Dittmann (2026) [3] point out the same issue in their work and report a lower flare rate for TRAPPIST-1 than some other studies using more sensitive instruments, because faint targets like this one bias a fixed 4? threshold toward only catching the biggest flares. My rate of 0.126 flares per day is well below the ~3.6 flares per day that Jackman et al. [9] found for TRAPPIST-1 using dedicated near infrared JWST monitoring which is more sensitive so the higher flare rate yield they got makes sense when compared to my result


Figure 7. TRAPPIST-1's single sector light curve, noisier than the others because it's so faint.

3.4 GJ 436
	I found zero flares in GJ 436's two sectors (50.7 days total), which fits with GJ 436 being a fairly quiet, older M dwarf [10]. No flares means no FFD to fit, obviously. The rotation search is more interesting as a cautionary tale here I suppose. The multi-sector periodogram peaked at 25.03 days, right at the floor of my widened 25 to 60 day search window (Figure 8), with a big 9 day bootstrap error on top of that. No sector gave a statistically significant independent peak at all, so the code correctly refused to confirm anything. GJ 436's published rotation period is closer to 40-44 days [10], well outside what a roughly 25 day per sector baseline can reliably measure with my methods. Since you basically need to see well over one full cycle to pin down a period for it. This ended up being a good check on my codes caution logic as instead of spitting out a number that happens to look close to a known literature value [10], it flagged the result as untrustworthy given what data was available.


Figure 8. GJ 436's periodogram shows only a weak, ringing alias pattern instead of a strong peak

3.5 Proxima Centauri
	Proxima Centauri had the longest baseline in my sample, 177 days across 7 kept sectors, and the second highest flare count, 148 events, giving a rate of 0.84 flares a day. Its FFD fits well with ? = 2.19 ± 0.03 (Figure 9), right in the typical M dwarf range reported in the literature [12].
	The rotation search was less successful here. The periodogram peaked at 20.59 days, again right at the edge of my search window, with a huge error bar (±12.3 days) and no significant independent sector detections (Figure 10). Proxima Centauri's published rotation period is closer to 83 days [11]. So it’s the same story as GJ 436, no single TESS sector is long enough to nail down a period nearly three times its own length, so it's not surprising, and it's reassuring that it validates the pipeline in that way. 


Figure 9. Flare frequency distribution for Proxima Centauri, the biggest single flare sample in my study.


Figure 10. Proxima Centauri's periodogram with low amplitude power and no single dominant peak which reflects a rotation period much longer than any TESS sector.

4. Discussion
	Two things stand out from all this. First, the pipeline's rotation periods for AD Leo and AU Mic, the two cases where multiple sectors independently agreed, match the literature well, while its periods for GJ 436 and Proxima Centauri, correctly flagged as unconfirmed, don't. That's exactly what I'd want out of the per-sector check. It's not just slapping an error bar on the result; it's telling the difference between a real signal and a sector gap issue. The common thread with my two failures is GJ 436 and Proxima Centauri both have published rotation periods, roughly 40-44 d and 83 d [10], that are long compared to a single ~25 day TESS sector, so no one sector can constrain them well, and the multi-sector fit ends up dominated by the aliasing pattern from the gaps between sectors rather than by the star's actual variability [6].
	Second, my fitted FFD power law indices (1.78 to 2.41, or 1.78 to 2.19 if you set AD Leo's known broken power law behavior aside) bracket the ? ? 1.99 ± 0.07 that Capistrant & Dittmann (2026) [3] find for their combined sample of lower activity M dwarfs, and lines up fine with their reported range of ? ? 1.6-2.5 across more active stars too. I used a much simpler, independently coded flare detection and fitting method here instead of the AltaiPony package [5] that most published TESS flare studies use, so this agreement is a good sign that my pipeline's logic is basically sound. 
	One caveat worth mentioning is that my flare energies, and by extension my FFDs, come from a simple integral of excess flux times stellar luminosity, without any of the injection recovery or synthetic flare testing that AltaiPony runs to characterize a light curve's detection sensitivity [5]. Because fainter, noisier stars like TRAPPIST-1 have a higher effective detection floor, direct comparisons of flare rate across my sample, as opposed to just the shape of each individual star's own FFD, should be taken with a grain of salt for this.

5. Conclusions
	I built and tested a TESS flare and rotation pipeline on five well studied M dwarfs. It successfully recovered literature agreed rotation periods for AD Leo and AU Mic by checking a multi-sector Lomb-Scargle fit against independent per-sector periodograms, and it correctly held back a confirmed rotation period for GJ 436 and Proxima Centauri, where the real periods are long compared to a single TESS sector length. Flare frequency power law indices for AD Leo, AU Mic, and Proxima Centauri (? = 1.78-2.41) fall inside the range reported in recent M dwarf TESS literature [3], and the small deviations I see, a steeper AD Leo, a shallower AU Mic, match previously reported broken power law behavior in those specific stars instead of pointing to a problem with my methods. TRAPPIST-1 and GJ 436 end up showing the two main limits of this kind of single mission photometric survey. A faint target with only one short sector can't really support a solid flare rate or rotation period, and a star with a rotation period longer than a single sector's can't have that period measured from TESS alone, no matter how much total observing time gets stitched together across multiple sectors.





References
[3] Capistrant, Benjamin K., and Jason Dittmann. “Stellar Flares in the TESS Light Curves of Planet-Hosting M Dwarfs.” The Astrophysical Journal, vol. 998, no. 1, 9 Feb. 2026, p. 173, 10.3847/1538-4357/ae1ddf.
[7] Carleo, I, et al. The GAPS Programme at TNG XXI -- a GIARPS Case-Study of Known Young Planetary Candidates: Confirmation of HD 285507 B and Refutation of AD Leo B. 2002.10562v1, 24 Feb. 2020. arXiv, https://arxiv.org/abs/2002.10562v1. Accessed 31 Aug. 2026.
[5] “Flare Science in Kepler, K2 and TESS Light Curves — AltaiPony 2.0.0 Documentation.” Altaipony.Readthedocs.Io, https://altaipony.readthedocs.io/en/latest/. Accessed 31 Aug. 2026.
[8] Gilbert, Emily A, et al. Flares, Rotation, and Planets of the AU Mic System From TESS Observations. 2109.03924v1, 8 Sept. 2021. arXiv, https://arxiv.org/abs/2109.03924v1. Accessed 31 Aug. 2026.
[4] Handberg, Rasmus, et al. “TESS Data for Asteroseismology: Photometry.” The Astronomical Journal, vol. 162, no. 4, 29 Sept. 2021, p. 170, 10.3847/1538-3881/ac09f1.
[10] Herrero-Cisneros, E, et al. The Atmosphere of the Warm Neptune GJ 436 B Probed With ESPRESSO. 2605.01390v1, 2 May 2026. arXiv, https://arxiv.org/abs/2605.01390v1. Accessed 31 Aug. 2026. 
[9] Jackman, James A G, et al. Extending Optical Flare Models to the UV: Results From Comparing of TESS and GALEX Flare Observations for M Dwarfs. 2210.15688v1, 27 Oct. 2022. arXiv, https://arxiv.org/abs/2210.15688v1. Accessed 31 Aug. 2026.
[1] Matson, Rachel A, et al. “Demographics of M Dwarf Binary Exoplanet Hosts Discovered by TESS.” The Astronomical Journal, vol. 169, no. 2, 16 Jan. 2025, pp. 76–76, 
[11] “Science From the in Situ Exploration of the Proxima Centauri System.” Arxiv.Org, 2026, https://arxiv.org/html/2604.20182v1. Accessed 31 Aug. 2026.
[6] VanderPlas, Jacob T. “Understanding the Lomb–Scargle Periodogram.” The Astrophysical Journal Supplement Series, vol. 236, no. 1, 11 May 2018, p. 16, 10.3847/1538-4365/aab766.
[12] Wargelin, B J, et al. Optical, UV, and X-Ray Evidence for a 7-Year Stellar Cycle in Proxima Centauri. 1610.03447v1, 11 Oct. 2016. arXiv, https://arxiv.org/abs/1610.03447v1. Accessed 31 Aug. 2026.
[2] Whitsett, Nathan. “Weathering a Stellar Temper Tantrum: How Space Weather Complicates Exoplanet Habitability.” Astrobites.Org, 16 Feb. 2026, https://astrobites.org/2026/02/16/stellar-temper-tantrum/. Accessed 31 Aug. 2026.











