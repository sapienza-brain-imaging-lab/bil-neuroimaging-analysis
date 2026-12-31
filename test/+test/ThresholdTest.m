classdef ThresholdTest < matlab.unittest.TestCase
	%THRESHOLDTEST Compare the thresholds of a statistical map with those of SPM
	%
	%  For each combination of height and extent thresholds, clusters and peaks
	%  of a contrast are compared with those found by the original functions of
	%  SPM. The volume and the surface are two separate families of tests, and
	%  no cluster crosses the border between two CIFTI structures. Contrasts can
	%  be T, F, or conjunctions.
	%
	%  The test needs real results, which are not part of the toolbox:
	%
	%    setenv('NI_TEST_RESULTS', '.../group-all/func/task-X_space-fsLR_glm.mat')
	%    setenv('NI_TEST_CONTRAST', 'CoherentVsFix')
	%    setenv('NI_TEST_OUTPUT', '.../some-folder')   % optional
	%    addpath('.../bil-neuroimaging-analysis/test')
	%    runtests('test.ThresholdTest')
	%
	%  If an output folder is given, the results of SPM, and the basins of the
	%  toolbox, are also saved there, to be compared with those of BrainShow
	%  (see its package @brainshow/spm).

	properties (TestParameter)
		height = struct( ...
			'unc01',	{{0.01, 'Unc'}}, ...
			'unc001',	{{0.001, 'Unc'}}, ...
			'fwe05',	{{0.05, 'FWE'}}, ...
			'fdr05',	{{0.05, 'FDR'}})
		extent = struct( ...
			'none',		{{1, 'Unc'}}, ...
			'unc05',	{{0.05, 'Unc'}}, ...
			'fdr05',	{{0.05, 'FDR'}}, ...
			'fwe05',	{{0.05, 'FWE'}})
	end

	properties (Constant)
		tolerance = 1e-6
	end

	properties
		stats
		family
	end

	methods (TestClassSetup)
		function loadResults (this)
			fileName = getenv('NI_TEST_RESULTS');
			this.assumeNotEmpty(fileName, 'NI_TEST_RESULTS has not been set.');
			contrast = getContrast(ni.load.results(string(fileName)), string(getenv('NI_TEST_CONTRAST')));
			this.stats = contrast.stats;
			this.family = readFamilies(this.stats, getSidecar(fileName));

			out = struct('map', getMapName(fileName), 'triangles', struct('L', [], 'R', []));
			surface = this.family(~[this.family.isVolume]);
			if ~isempty(surface)
				out.triangles = surface.hemisphere;
			end
			export(out, "");
		end
	end

	methods (Test)
		function testThreshold (this, height, extent)
			this.stats.threshold = ni.results.Threshold(height{:}, extent{:});
			cluster = sortrows(readTable(this.stats.cluster, ["Size", "UncorrectedP", "FweP", "TopoFdrP"]));
			peak = sortrows(readTable(this.stats.peak, ["UncorrectedP", "FweP", "FdrP", "TopoFdrP"]));

			applied = extent;
			if any([this.family.n] > 1) && strcmp(extent{2}, 'FDR')
				applied{1} = 1; % ignored: conjunctions have no cluster FDR
			end
			spmCluster = zeros(0,6);
			spmPeak = zeros(0,6);
			for f = this.family
				[c, p] = spmResults(f, height, applied);
				spmCluster = [spmCluster; c]; %#ok<AGROW>
				spmPeak = [spmPeak; p]; %#ok<AGROW>
			end
			% Columns are: volume, statistic, and those above
			this.verifyEqual(cluster, sortrows(spmCluster), 'AbsTol', this.tolerance, 'Clusters');
			this.verifyEqual(peak, sortrows(spmPeak), 'AbsTol', this.tolerance, 'Peaks');

			if applied{1} < 1 && ~isempty(cluster)
				column = 3 + find(strcmp(extent{2}, {'Unc', 'FWE', 'FDR'}));
				this.verifyLessThan(cluster(:, column), applied{1}, 'Clusters that are not significant');
			end
			this.verifyTrue(all(peak(:,6) <= 1), 'Corrected p-values above 1');

			basin = readTable(this.stats.basin, ["Size", "Depth", "Volume"]);
			this.verifyTrue(all(isfinite(basin), 'all'), 'Basins with infinite depth or volume');

			out = struct('height', {height}, 'extent', {extent}, ...
				'clusters',	{num2cell(sortrows(spmCluster), 2)}, ...
				'peaks',	{num2cell(sortrows(spmPeak), 2)}, ...
				'basins',	{num2cell(basin, 2)});
			export(out, "_" + height{2} + height{1} + "_" + extent{2} + extent{1});
		end
	end
end

function export (out, suffix)
	folder = getenv('NI_TEST_OUTPUT');
	if isempty(folder), return; end
	[~, name] = fileparts(getenv('NI_TEST_RESULTS'));
	fid = fopen(fullfile(folder, name + "_" + getenv('NI_TEST_CONTRAST') + suffix + ".json"), 'w');
	fwrite(fid, jsonencode(out));
	fclose(fid);
end

%% Results of the toolbox

function X = readTable (object, columns)
	% As a matrix, whose first columns are: whether it is in the volume, and
	% the value of the peak
	if isempty(object)
		X = zeros(0, 2 + length(columns));
		return;
	end
	T = table(object);
	names = string(T.Properties.VariableNames);
	value = names(ismember(names, ["T", "F"]));
	X = [~startsWith(string(T.Structure), "Cortex"), double(T{:, [value, columns]})];
end

function fileName = getMapName (resultsFile)
	fileName = extractBefore(string(resultsFile), "_glm.mat") + ...
		"_contrast-" + getenv('NI_TEST_CONTRAST') + "_stat-" + ["t", "F"] + "_boldmap.dscalar.nii";
	fileName = fileName(isfile(fileName));
end

function info = getSidecar (resultsFile)
	info = jsondecode(fileread(replace(getMapName(resultsFile), ".dscalar.nii", ".json")));
end

%% The same results, by the original functions of SPM

function family = readFamilies (stats, info)
	% Values and positions of all the elements of the volume, and of the surface
	stats.threshold = ni.results.Threshold(1, 'Unc', 1, 'Unc');
	D = dataset(stats);
	data = double(D.data(1,:));
	structure = stats.space.structure;
	last = cumsum([structure.dim]);
	family = struct('isVolume', {}, 'z', {}, 'xyz', {}, 'R', {}, 'V2R', {}, 'mesh', {}, 'hemisphere', {}, 'df', {}, 'STAT', {}, 'n', {});

	z = {}; xyz = {}; vz = {}; vert = {}; face = {}; numNodes = 0;
	hemisphere = struct('L', [], 'R', []);
	dims = stats.space.volume.numVoxels;
	for i=1:length(structure)
		s = structure(i);
		value = data(last(i)-s.dim+1:last(i));
		if isa(s, 'ni.types.structures.VoxelSet')
			% Each structure is moved away from the others, so that SPM never
			% joins two of them
			[x,y,w] = ind2sub(dims, s.voxelList(:)');
			z{end+1} = value; %#ok<AGROW>
			xyz{end+1} = [x + (dims(1)+2)*(i-1); y; w]; %#ok<AGROW>
		else
			G = getGeometry(s, stats.space.volume);
			triangle = reshape(s.nodeList(G.triangle), [], 3);
			vz{end+1} = value; %#ok<AGROW>
			vert{end+1} = s.nodeList(:)' + numNodes; %#ok<AGROW>
			face{end+1} = triangle + numNodes; %#ok<AGROW>
			numNodes = numNodes + s.numNodes;
			side = extractAfter(string(s.brainStructure), "Cortex");
			hemisphere.(extractBefore(side, 2)) = struct('numVertices', s.numNodes, 'triangles', triangle - 1);
		end
	end

	df = info.DegreesOfFreedom(:)';
	if ~isempty(z)
		family(end+1) = struct('isVolume', true, 'z', cat(2,z{:}), 'xyz', cat(2,xyz{:}), ...
			'R', info.ReselCounts.Volume(:)', 'V2R', info.VoxelsToResels.Volume, ...
			'mesh', [], 'hemisphere', [], 'df', df, 'STAT', info.Distribution, 'n', info.NumberOfContrasts);
	end
	if ~isempty(vz)
		vert = cat(2,vert{:});
		mesh = struct('faces', cat(1,face{:}), 'vertices', zeros(numNodes,3));
		family(end+1) = struct('isVolume', false, 'z', cat(2,vz{:}), 'xyz', [vert; ones(2,length(vert))], ...
			'R', info.ReselCounts.Surface(:)', 'V2R', info.VoxelsToResels.Surface, ...
			'mesh', mesh, 'hemisphere', hemisphere, 'df', df, 'STAT', info.Distribution, 'n', info.NumberOfContrasts);
	end
end

function [cluster, peak] = spmResults (f, height, extent)
	cluster = zeros(0,6);
	peak = zeros(0,6);
	mesh = {f.mesh};
	if f.isVolume, mesh = {}; end
	[df, STAT, z, xyz, R, n] = deal(f.df, f.STAT, f.z, f.xyz, f.R, f.n);
	S = length(z);
	sorted = sort(z, 'descend')';
	Pv = spm_z2p(sorted, df, STAT, n);
	switch height{2}
		case 'Unc'
			u = spm_u(height{1}^(1/n), df, STAT);
		case 'FWE'
			u = spm_uc(height{1}, df, STAT, R, n, S);
		case 'FDR'
			% As spm_uc_FDR when it reads an image
			i = find(Pv <= (1:S)'/S*height{1}, 1, 'last');
			u = Inf;
			if ~isempty(i), u = sorted(i); end
	end
	above = z >= u;
	if ~any(above), return; end

	if f.isVolume
		[N, Z, ~, A] = spm_max(z(above), xyz(:,above));
	else
		[N, Z, ~, A] = spm_mesh_max(z(above), xyz(:,above), f.mesh);
	end
	[~, Pp] = spm_uc_peakFDR(0.05, df, STAT, R, n, z, xyz, u, mesh{:});
	[~, Pc] = spm_uc_clusterFDR(0.05, df, STAT, R, n, z, xyz, f.V2R, u, mesh{:});
	if n > 1, Pc = []; end % as spm_getSPM: conjunctions have no cluster FDR
	keep = false(size(A));
	for a = unique(A(:))'
		j = find(A == a);
		k = N(j(1)) * f.V2R;
		[Pk, Pn] = spm_P(1, k, u, df, STAT, R, n, S);
		Pk(isnan(Pk)) = 0; % the expected number of clusters is zero
		Pq = spm_P_clusterFDR(k, df, STAT, R, n, u, Pc(:));
		p = struct('Unc', Pn, 'FWE', Pk, 'FDR', Pq);
		if extent{1} < 1 && p.(extent{2}) >= extent{1}, continue; end
		keep(j) = true;
		cluster(end+1,:) = [f.isVolume, max(Z(j)), N(j(1)), Pn, Pk, Pq]; %#ok<AGROW>
	end
	for value = reshape(Z(keep), 1, [])
		peak(end+1,:) = [f.isVolume, value, ...
			spm_P(1, 0, value, df, STAT, 1, n, S), ...
			spm_P(1, 0, value, df, STAT, R, n, S), ...
			spm_P_FDR(value, df, STAT, n, Pv), ...
			spm_P_peakFDR(value, df, STAT, R, n, u, Pp(:))]; %#ok<AGROW>
	end
end
