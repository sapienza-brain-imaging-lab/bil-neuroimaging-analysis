# BIL Neuroimaging Analysis Toolbox

Statistical analysis of functional brain images in MATLAB: general linear models, multivariate patterns and dynamic causal models. Analyses work in the same way on volumes, on cortical surfaces and on data that combine the two.

- [BIL Neuroimaging Analysis Toolbox](#bil-neuroimaging-analysis-toolbox)
	- [Requirements](#requirements)
	- [Analysis of one subject](#analysis-of-one-subject)
	- [Contrasts](#contrasts)
	- [Results](#results)
	- [Regions](#regions)
	- [Group analysis](#group-analysis)
	- [Multivariate patterns](#multivariate-patterns)
	- [Dynamic causal models](#dynamic-causal-models)
	- [SPM](#spm)
	- [License](#license)

## Requirements

- MATLAB R2024b or later
- [SPM](https://www.fil.ion.ucl.ac.uk/spm/)
- [BIL Neuroimaging Data Toolbox](https://github.com/sapienza-brain-imaging-lab/bil-neuroimaging-data) and the toolboxes it needs
- [Simple Log Toolbox](https://github.com/sapienza-brain-imaging-lab/matlab-simple-log)
- Image Processing Toolbox, only for the clusters and the peaks of volumes

The images must be already preprocessed, for example with [fMRIPrep](https://fmriprep.org). To find them in a BIDS dataset, use the [BIL Neuroimaging BIDS Toolbox](https://github.com/sapienza-brain-imaging-lab/bil-neuroimaging-bids).

## Analysis of one subject

```matlab
folder = "/data/sub-01";
for run = 1:2
	name = fullfile(folder, "run-" + run);
	events = readtsv(name + "_events.tsv");              % onset, duration, trial_type
	scan(run) = ni.reference.dataset.TimeSeries(name + "_bold.nii.gz", ...
		"run " + run, protocol=ni.glm.fmri.Protocol(events));
end

G = glm(scan, smoothing=6, contrast=["face - house", "face; house"]);
R = estimate(G, "results", "sub-01_glm");
```

The results are saved in the folder `results`. Without the names of a folder and of a file, they are only kept in memory. To read them again:

```matlab
R = ni.load.results("results/sub-01_glm.mat");
```

`help ni.reference.dataset.TimeSeries/glm` lists all the options: confounds, filters, basis functions, parametric modulations, serial correlations...

## Contrasts

| Definition       | Contrast                                          |
| ---------------- | ------------------------------------------------- |
| `"face - house"` | T: the first condition is greater than the second |
| `"face; house"`  | F: effect of any of the two                       |
| `"face;"`        | F with one row                                    |

To choose the names, use `ni.glm.contrast.define`. Contrasts can be joined with `&`:

```matlab
C = ni.glm.contrast.define("faces", "face", "difference", "face - house", "both", "faces & difference");
G = glm(scan, smoothing=6, contrast=C);
```

## Results

```matlab
map = getContrast(R, "face - house").stats;
map.threshold = ni.results.Threshold(0.001, "Uncorrected", 0.05, "FWE");   % height, extent

map.cluster(1)
table(map.peak)
saveTable(map, "faces.tsv");
save(map, "faces.dscalar.nii");
```

The threshold types are `"Uncorrected"`, `"FWE"` and `"FDR"`.

## Regions

```matlab
region = ni.region.Sphere;
region.center = [-40, -52, -20];
region.radius = 8;

E = extract(R, region, summaryFcn="mean", percentSignalChange=true);
E.beta             % one value for each column of the model
E.contrast         % the contrasts in the region
```

## Group analysis

Use one map for each subject, such as the effects of a contrast saved by the analysis of each of them:

```matlab
for i = 1:12
	data(i,1) = ni.reference.dataset.Map(sprintf("sub-%02d_face.nii.gz", i));
	data(i,2) = ni.reference.dataset.Map(sprintf("sub-%02d_house.nii.gz", i));
end

G = ni.glm.basic.OneSampleTTest("face");
G.data = data(:,1);
R1 = estimate(G);

G = ni.glm.basic.Anova(["face", "house"], "face - house", repeatedMeasures=true);
G.data = data;
R2 = estimate(G);
```

## Multivariate patterns

Dissimilarity of the patterns of activity of each pair of conditions, in regions or in a searchlight, and their comparison with a model:

```matlab
M = ni.mvpa.MvpaDataset(R);
patterns = ni.mvpa.Patterns.regional(R.space, region);
D = rdm(M, patterns, distance="crossnobis");
```

The distances are `"euclidean"`, `"correlation"`, `"mahalanobis"` and `"crossnobis"`. The last needs two runs or more. With three conditions or more, `rsa(D, model)` compares the distances with those of a model.

## Dynamic causal models

```matlab
region = ni.dcm.Region(["V1", "FFA"]);
condition = ni.dcm.Condition(["face", "house"]);
model = ni.dcm.Model(regions=region, conditions=condition);
forward = connect(model, region(1), region(2));
drive(model, condition, region(1));
modulate(model, condition(1), forward);
matrices(model)
```

`estimate(model, R, regions)` estimates the model from the results of a subject and the regions with those names. `peb` compares the subjects.

## SPM

SPM does part of the computations. The tests of the toolbox compare models, group analyses, thresholds and dynamic causal models with those estimated by SPM.

```matlab
SPM = toSPM(glm(scan, smoothing=6));     % the design, as a structure of SPM
```

`ni.load.results` also reads the `SPM.mat` files.

## License

Copyright (C) 2026 Brain Imaging Laboratory

This project is free software, licensed under the GNU General Public License, version 2 or (at your option) any later version - see the [LICENSE](toolbox/LICENSE) file for details.

Some functions are modified from [SPM](https://www.fil.ion.ucl.ac.uk/spm/), by the Wellcome Centre for Human Neuroimaging, that has the same license. Others come from the [CONN Toolbox](https://web.conn-toolbox.org), from [covShrinkage](https://github.com/oledoit/covShrinkage) by Olivier Ledoit and from [LDA](https://www.mathworks.com/matlabcentral/fileexchange/29673-lda-linear-discriminant-analysis) by Will Dwinnell and Deniz Sevis, with [their licenses](toolbox/third-party-licenses.txt).
