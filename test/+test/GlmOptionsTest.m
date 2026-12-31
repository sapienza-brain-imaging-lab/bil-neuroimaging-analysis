classdef GlmOptionsTest < matlab.unittest.TestCase
	%GLMOPTIONSTEST Test how GLM options read and save precomputed distances
	%
	%    addpath('.../bil-neuroimaging-analysis/test')
	%    runtests('test.GlmOptionsTest')

	properties
		folder
		distances
	end

	methods (TestMethodSetup)
		function createDistances (this)
			this.folder = string(this.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder);
			[x, y] = meshgrid(0:2:20);
			mesh = ni.space.surface.Mesh([x(:), y(:), zeros(numel(x),1)], delaunay(x(:), y(:)));
			mesh.brainStructure = ni.types.BrainStructure.CortexLeft;
			this.distances = ni.space.surface.GeodesicDistances.compute(mesh, 5);
		end
	end

	methods (Test)
		function testCompareCustomizeProtocol (this)
			options = @(name) ni.glm.fmri.ParadigmOptions(customizeProtocol=name);
			this.verifyTrue(isequal(options("sin"), options("sin")));
			this.verifyFalse(isequal(options("sin"), options("cos")));
		end

		function testExtractionOptions (this)
			options = ni.results.ExtractionOptions(adjustMode="none", percentSignalChange=true);
			this.verifyEqual(options.adjustMode, "none");
			this.verifyTrue(options.percentSignalChange);
		end

		function testReadFromJson (this)
			save(this.distances, fullfile(this.folder, "atlas.geodist"));
			options = readOptions(this, '{"smoothing":6,"precomputedDistanceFiles":"atlas.geodist"}');
			this.verifyEqual(options.precomputedDistances.numNodes, this.distances.numNodes);
		end

		function testNotRequested (this)
			options = readOptions(this, '{"smoothing":6}');
			this.verifyEmpty(options.precomputedDistances);
		end

		function testFileIsNotRewritten (this)
			source = fullfile(this.folder, "atlas.geodist");
			save(this.distances, source);
			options = readOptions(this, jsonencode(struct('precomputedDistanceFiles', source)));
			before = fileread(source);

			saved = fullfile(this.folder, "results", "options.json");
			io.mkdir(fileparts(saved));
			io.jsonencode(options, saved);
			this.verifyEqual(fileread(source), before);
			options = io.jsondecode(saved, 'ni.glm.fmri.FmriGlmOptions');
			this.verifyNotEmpty(options.precomputedDistances);
		end

		function testRelativeFileIsNotCopied (this)
			source = fullfile(this.folder, "atlas.geodist");
			save(this.distances, source);
			options = readOptions(this, '{"precomputedDistanceFiles":"atlas.geodist"}');

			% To another file: it refers to the original one
			results = fullfile(this.folder, "results", "sub-01");
			io.mkdir(results);
			io.jsonencode(options, fullfile(results, "options.json"));
			this.verifyEmpty(dir(fullfile(results, "*.geodist")));
			saved = io.jsondecode(fullfile(results, "options.json"), 'ni.glm.fmri.FmriGlmOptions');
			this.verifyEqual(saved.precomputedDistances.numNodes, this.distances.numNodes);
			this.verifyTrue(isequal(saved, options));

			% To a text, such as in the log, from a folder without any file
			this.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(results));
			io.jsonencode(options);
			this.verifyEmpty(dir("*.geodist"));
		end

		function testSaveObject (this)
			% Distances given as an object are saved near the options
			options = ni.glm.fmri.FmriGlmOptions(precomputedDistances=this.distances);
			saved = fullfile(this.folder, "options.json");
			io.jsonencode(options, saved);
			options = io.jsondecode(saved, 'ni.glm.fmri.FmriGlmOptions');
			this.verifyEqual(options.precomputedDistances.numNodes, this.distances.numNodes);
		end
	end

	methods (Access = private)
		function options = readOptions (this, json)
			fileName = fullfile(this.folder, "input.json");
			writelines(json, fileName);
			options = io.jsondecode(fileName, 'ni.glm.fmri.FmriGlmOptions');
		end
	end
end
