# Data, software and attribution

**Historical code.** The author's files carried forward from the public v1.2 code deposit retain the notice reproduced below. Third-party inputs retain their own terms. [OSF code and data release](https://doi.org/10.17605/OSF.IO/XPA4S)

## Survey data

**Malaria Atlas Project.** The archive uses the public Uganda *Plasmodium falciparum* survey-point export for version 202406. MAP makes the survey records supplied by the contributing groups available under its open-access policy and asks users to cite the original sources. The Creative Commons license on MAP's modeled maps is a separate matter. Original survey references, diagnostic methods and permissions fields accompany the frozen R export. Additional file 1, Table 1.1, credits the nine sources retained for the simulation. The project merged, screened and modeled these records. The 57 analytic sites come from records in nine sources: Talisuna (2009, as credited in MAP), Brooker et al. (2012), Nankabirwa et al. (2013), Proietti et al. (2011), Wanzirah et al. (2015), Stothard et al. (2011), Betson et al. (2014), Al-Shehri et al. (2016), and Nsobya et al. (2021). The frozen export preserves provider masking. It includes no DHS coordinates acquired from restricted-access DHS products. [MAP terms](https://malariaatlas.org/open-access-policy/) · [Data interface and source definitions](https://doi.org/10.1186/s12936-018-2500-5)

**Yemen.** The World Health Organization supplied the *Yemen: Cholera Outbreak Epidemiology Update Data*, published via the Humanitarian Data Exchange, managed by UN OCHA. The supplied governorate series is the HDX resource identified by UUID 27b2c21a-df58-4861-9b6e-d0b45a62da90. The authors chose the 18 February 2018 governorate records and calculated or used the corresponding simulated baseline inputs. The author's code supplies approximate governorate coordinates. The source dataset is licensed under CC BY 3.0 IGO. [Dataset](https://data.humdata.org/dataset/yemen-cholera-outbreak-daily-epidemiology-update) · [License](https://creativecommons.org/licenses/by/3.0/igo/)

**Louisiana.** COVID-19 Data Repository by the Center for Systems Science and Engineering (CSSE) at Johns Hopkins University. Copyright Johns Hopkins University 2020. Source data are licensed under CC BY 4.0. The trial simulation uses a derived subset of 64 Louisiana parishes with coordinates, population, cumulative confirmed cases through 15 April 2020, and a derived baseline proportion. [Repository and terms](https://github.com/CSSEGISandData/COVID-19) · [Dong, Du and Gardner](https://doi.org/10.1016/S1473-3099(20)30120-1) · [License](https://creativecommons.org/licenses/by/4.0/)

## Terrain and software

**Terrain.** Mapzen Terrain Tiles on AWS provided elevations through the R package elevatr. Global GMTED2010 and SRTM terrain data are courtesy of the U.S. Geological Survey. Global ETOPO1 terrain data are from the U.S. National Oceanic and Atmospheric Administration. The cache supplies site elevations and the offline figure extracts numeric terrain and marker data from the v1.2 study illustration. The display surface is clipped for visualization; the provider's record lists additional sources by geographic coverage. [Mapzen on AWS](https://registry.opendata.aws/terrain-tiles/) · [Provider attribution](https://github.com/tilezen/joerd/blob/master/docs/attribution.md) · [elevatr](https://cran.r-project.org/package=elevatr)

**Springer Nature template.** The unchanged journal class `sn-jnl.cls` carries the LaTeX Project Public License 1.3c or later. The unchanged `sn-vancouver-num.bst` carries the LaTeX Project Public License 1.3 or later. Original notices remain in each file. [Springer Nature author support](https://www.springernature.com/gp/authors/campaigns/latex-author-support) · [LaTeX Project Public License](https://www.latex-project.org/lppl/)

**Software dependencies.** The R package and system dependencies listed in the environment lock and reproduction guide have their own licenses. The extracted numeric display grid is supplied for offline reproduction. The original HTML widget, including its third-party JavaScript, is available in the historical OSF deposit.

## Original license text

MIT License

Copyright (c) 2026 Patrick Iben

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

Note: bundled third-party DATA snapshots (JHU CSSE COVID-19; WHO/HDX Yemen
cholera) retain their original sources' licenses/terms; see README.md.
