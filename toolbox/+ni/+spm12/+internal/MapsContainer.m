classdef MapsContainer < handle
	properties (GetAccess = public, SetAccess = immutable)
		structure
		numVolumes
	end

	properties (GetAccess = ?ni.spm12.vol, SetAccess = immutable)
		datasetContainer
	end

	properties (Access = private, Transient)
		map
		surfref
	end

	methods
		function this = MapsContainer (container, structure)
			arguments
				container(1,1)	ni.spm12.internal.DatasetContainer
				structure(1,:)	string {mustBeMember(structure, ["volume","surface","lefthemi","righthemi"])} = string.empty
			end

			this.structure = structure(1);
			this.numVolumes = container.numVolumes;
			this.datasetContainer = container;
			for i=2:length(structure)
				this(i) = ni.spm12.internal.MapsContainer(container, structure(i)); %#ok<AGROW>
			end
		end

		function V = spm_vol (this)
			arguments
				this(1,:)	ni.spm12.internal.MapsContainer
			end

			V = cell(size(this));
			for i=1:length(this)
				V{i} = ni.spm12.vol(this(i));
			end
			V = cat(1, V{:});
		end
	end

	methods (Access = ?ni.spm12.vol)
		function map = getMap (this, n)
			arguments
				this(1,:)	ni.spm12.internal.MapsContainer
				n(1,:)		double {mustBeInteger, mustBePositive}
			end

			map = ni.dataset.Map.empty;
			for i=1:length(this)
				if isempty(this(i).map)
					obtainMaps(this(i));
				end
				map(i) = this(i).map.map(n(i));
			end
		end

		function mesh = getSurface (this)
			if this.structure ~= "volume" && isempty(this.surfref)
				m = getMap(this, 1);
				this.surfref = ni.spm12.surfref(m.space);
			end
			mesh = this.surfref;
		end

		function xyz = getLocation (this)
			m = getMap(this, 1);
			xyz = getLocation(m);
		end
	end

	methods (Access = private)
		function obtainMaps (this)
			dset = this.datasetContainer.dataset;
			switch this.structure
				case "volume"
					this.map = maps(dset, 'Structures', isVolume(dset.space.structure));
				case "surface"
					this.map = maps(dset, 'Structures', isSurface(dset.space.structure));
				case "lefthemi"
					j = isSurface(dset.space.structure);
					if any(j)
						j(j) = [dset.space.structure(j).brainStructure] == ni.types.BrainStructure.CortexLeft;
					end
					this.map = maps(dset, 'Structures', j);
				case "righthemi"
					j = isSurface(dset.space.structure);
					if any(j)
						j(j) = [dset.space.structure(j).brainStructure] == ni.types.BrainStructure.CortexRight;
					end
					this.map = maps(dset, 'Structures', j);
			end
		end
	end
end