classdef DatasetContainer < handle
	properties (GetAccess = public, SetAccess = private, Dependent)
		dataset
		name
		numVolumes
	end

	properties (Access = private)
		generator
	end

	properties (Access = private, Transient)
		prDataset
		prNumVolumes = 0
	end

	methods
		function this = DatasetContainer (dataset, numVolumes)
			arguments
				dataset(1,1)	{mustBeA(dataset, ["function_handle", "ni.dataset.Dataset"])}
				numVolumes(1,1)	double {mustBeInteger, mustBeNonnegative} = 0
			end

			if isa(dataset, 'ni.dataset.Dataset')
				this.prDataset = dataset;
				this.prNumVolumes = dataset.rows.dim;
			else
				this.generator = dataset;
				this.prNumVolumes = numVolumes;
			end
		end

		function dset = get.dataset (this)
			if isempty(this.prDataset)
				loadDataset(this);
			end
			dset = this.prDataset;
		end

		function name = get.name (this)
			dset = this.dataset;
			if isempty(dset.source)
				name = 'nofile.nii';
			else
				name = char(dset.source.file.absoluteName);
			end
		end

		function n = get.numVolumes (this)
			if this.prNumVolumes == 0
				loadDataset(this);
			end
			n = this.prNumVolumes;
		end

		function structure = structures (this, splitHemispheres)
			arguments
				this(1,1)				ni.spm12.internal.DatasetContainer
				splitHemispheres(1,1)	logical = false
			end

			s = isSurface(this.dataset.space.structure);
			if all(s)
				structure = string.empty;
			else
				structure = "volume";
			end
			if any(s)
				if splitHemispheres
					l = [this.dataset.space.structure(s).brainStructure] == ni.types.BrainStructure.CortexLeft;
					if any(l)
						structure(end+1) = "lefthemi";
					end
					if ~all(l)
						structure(end+1) = "righthemi";
					end
				else
					structure(end+1) = "surface";
				end
			end
		end
	end

	methods (Access = private)
		function loadDataset (this)
 			dset = this.generator();
			assert(isa(dset, 'ni.dataset.Dataset') && isscalar(dset), ...
				'A generator function must return a scalar dataset.');
			assert(hasBrainModel(dset), 'This dataset has no brain models.');
			if this.prNumVolumes > 0
				assert(dset.rows.dim == this.prNumVolumes, ...
					'Wrong number of rows in this dataset.');
			end
			this.prDataset = dset;
			this.prNumVolumes = dset.rows.dim;
		end
	end
end