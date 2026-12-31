function D = vol2dataset (V, arg)
	arguments
		V(:,1)					{mustBeA(V, ["struct","ni.spm12.vol"])}
		arg.xyz(3,:)			double {mustBeInteger, mustBePositive}
		arg.surface				ni.spm12.surfref {mustBeScalarOrEmpty} = ni.spm12.surfref.empty
		arg.repetitionTime(1,1)	double {mustBeReal, mustBePositive, mustBeFinite}
		arg.directory(1,1)		string {mustBeFolder}
	end

	if isfield(arg, 'repetitionTime')
		dimension1 = ni.types.dimensions.Series;
		dimension1.start = 0;
		dimension1.step = arg.repetitionTime;
		dimension1.unit = ni.types.dimensions.SeriesUnit.Seconds;
		dimension1.numPoints = length(V);
	else
		dimension1 = ni.types.dimensions.Maps;
		dimension1.map = ni.types.Map({V.fname});
	end

	spm_check_orientations(V);
	dim = V(1).dim;
	if isfield(arg, 'xyz')
		ind = sub2ind(dim, arg.xyz(1,:), arg.xyz(2,:), arg.xyz(3,:));
	else
		ind = 1:prod(dim);
		[x,y,z] = ind2sub(dim, ind);
		arg.xyz = [x; y; z];
		clear x y z
	end

	dimension2 = ni.types.dimensions.BrainModel;
	if isempty(arg.surface)
		dimension2.volume = ni.space.volume.Volume(dim);
		dimension2.volume.matrix = V(1).mat;
		dimension2.structure = ni.types.structures.VoxelSet;
		dimension2.structure.voxelList = ind;
	else
		mask = false(dim);
		mask(ind) = true;
		dimension2.structure = structures(arg.surface, mask);
		clear mask
	end

	if isstruct(V) && isfield(arg, 'directory')
		fname = cellstr(io.abspath({V.fname}, arg.directory));
		[V.fname] = fname{:};
		if spm_mesh_detect(V)
			if isobject(V(1).private.cdata)
				fname = arrayfun(@(x)x.private.cdata.fname, V, 'UniformOutput', false);
				fname = io.abspath(fname, arg.directory);
				for i=1:length(V)
					V(i).private.private.data{1}.data.fname = fname{i};
				end
			end
		else
			for i=1:length(V)
				V(i).private.dat.fname = fname{i};
			end
		end
	end

	if isempty(V(1).dt)
		dt = "Double";
	else
		dataTypes = [1 256 2 4 512 8 768 1024 1280 16 64 1536 32 1792 2048 128 2304];
		dataNames = ["Binary", "Int8", "Uint8", "Int16", "Uint16", "Int32", ...
			"Uint32", "Int64", "Uint64", "Single", "Double", "Float128", "Complex64", ...
			"Complex128", "Complex256", "RGB", "RGBA"];
		dt = dataNames(V(1).dt(1) == dataTypes);
	end
	dat = data.cache( ...
		@(~)spm_get_data(V, arg.xyz), ...
		[length(V), size(arg.xyz,2)], ...
		dt, true);

	D = ni.dataset.Dataset(dimension1, dimension2, dat);
	if ~isempty(arg.surface)
		addSurface(D, [arg.surface.surface]);
	end
end
