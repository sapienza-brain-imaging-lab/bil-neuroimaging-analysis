classdef Patterns
	properties (GetAccess = public, SetAccess = immutable)
		type(1,1)			string
		numPatterns(1,1)	double
		numElements(1,1)	double
		origSpace(1,1)		ni.types.dimensions.BrainModel
		destSpace(1,1)		ni.types.dimensions.Spatial = ni.types.dimensions.Parcels
		mask(:,:)			logical
	end

	methods (Static)
		function this = generate (origSpace, options, arg, arg2)
			arguments
				origSpace(1,1)	ni.types.dimensions.BrainModel
				options(1,1)	ni.mvpa.PatternOptions = ni.mvpa.PatternOptions
				arg.?ni.mvpa.PatternOptions
				arg2.structures(1,:)	ni.types.BrainStructure = ni.types.BrainStructure.empty
			end

			fn = fieldnames(arg);
			for i=1:length(fn)
				options.(fn{i}) = arg.(fn{i});
			end

			this = ni.mvpa.Patterns.regional(origSpace, options.regions, ...
				options.extractionOptions, structures=arg2.structures);
			if options.searchlightRadius > 0
				this = [this, ni.mvpa.Patterns.searchlight(origSpace, ...
					radius=options.searchlightRadius, ...
					minExtent=options.searchlightMinExtent)];
			end
		end

		function this = regional (origSpace, regions, options, arg, arg2)
			arguments
				origSpace(1,1)	ni.types.dimensions.BrainModel
				regions(1,:)	ni.region.Region = ni.region.Region.empty
				options(1,1)	ni.region.ExtractionOptions = ni.region.ExtractionOptions
				arg.?ni.results.ExtractionOptions
				arg2.structures(1,:)	ni.types.BrainStructure
			end

			fn = fieldnames(arg);
			for i=1:length(fn)
				options.(fn{i}) = arg.(fn{i});
			end

			hasRegions = ~isempty(regions);
			hasStructures = isfield(arg2, 'structures') && ~isempty(arg2.structures);
			if hasRegions || hasStructures
				destSpace = ni.types.dimensions.Parcels;
				destSpace.parcel = ni.types.structures.Parcel(string([regions.name]));
				mask = sparse(~isnan(apply(regions, origSpace, options, returnDataset=false)));
				if hasStructures
					[names, matrix] = build_structure_rois(origSpace, arg2.structures);
					parcels = ni.types.structures.Parcel(string(names));
					names = num2cell(names);
					[parcels.brainStructure] = deal(names{:});

					destSpace.parcel = [destSpace.parcel, parcels];
					mask = [mask; matrix];
				end
				this = ni.mvpa.Patterns("regional", origSpace, destSpace, mask);
			else
				this = ni.mvpa.Patterns.empty;
			end

		end

		function this = searchlight (origSpace, arg)
			arguments
				origSpace(1,1)			ni.types.dimensions.BrainModel
				arg.radius(1,1)			double {mustBeInteger, mustBePositive} = 3
				arg.minExtent(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
			end

			str = origSpace.structure;
			idx = indices(origSpace, Collapse=false);

			mat = cell(size(str));
			for i=1:length(str)
				g = getGeometry(str(i), origSpace.volume);
				mat{i} = neighborhood(g, arg.radius);
			end
			n = sum(cellfun(@nnz, mat));
			mask = sparse([], [], logical.empty, origSpace.dim, origSpace.dim, n);
			for i=1:length(str)
				mask(idx{i},idx{i}) = mat{i}; %#ok<SPRIX>
			end
			searchlightMask = sum(mask,2) >= arg.minExtent;
			destSpace = mask_space(origSpace, searchlightMask);
			mask = mask(searchlightMask,:);
			this = ni.mvpa.Patterns("searchlight", origSpace, destSpace, mask);
		end
	end

	methods
		function this = Patterns (type, origSpace, destSpace, mask)
			arguments
				type(1,1)			string {mustBeNonzeroLengthText}
				origSpace(1,1)		ni.types.dimensions.BrainModel
				destSpace(1,1)		ni.types.dimensions.Spatial
				mask(:,:)			logical
			end

			assert(isequal(size(mask), [destSpace.dim, origSpace.dim]), 'Wrong mask size: should be %d by %d.', destSpace.dim, origSpace.dim);
			this.type = type;
			this.numPatterns = destSpace.dim;
			this.numElements = origSpace.dim;
			this.origSpace = origSpace;
			this.destSpace = destSpace;
			this.mask = mask;
		end
	end
end

function [name, matrix] = build_structure_rois (space, structure)
	[ex, idx] = ismember(structure, [space.structure.brainStructure]);
	if ~all(ex)
		error('The specified structures do not exist.');
	end
	col = indices(space, idx, Collapse=false);
	len = cellfun(@length, col);
	row = arrayfun(@(x,y)repmat(x,y,1), 1:length(col), len, UniformOutput=false);
	matrix = sparse(cat(1, row{:}), cat(2, col{:})', true(sum(len),1), length(col), space.dim);
	name = string(structure)';
end

function space = mask_space (space, searchlightMask)
	vol = isVolume(space.structure);
	datasetIdx = indices(space, Collapse=false);
	mask = cellfun(@(x)searchlightMask(x), datasetIdx, UniformOutput=false);
	valid = true(size(mask));
	for i=1:length(space.structure)
		if any(mask{i})
			if vol(i)
				space.structure(i).voxelList = space.structure(i).voxelList(mask{i});
			else
				space.structure(i).nodeList = space.structure(i).nodeList(mask{i});
			end
		else
			valid(i) = false;
		end
	end
	space.structure = space.structure(valid);
end
