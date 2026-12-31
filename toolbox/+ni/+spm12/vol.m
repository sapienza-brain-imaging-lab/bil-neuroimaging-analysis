classdef vol
	properties (Access = public, Dependent)
		fname
		dim
	end

	properties (Access = public)
		dt(1,2)			double = [64, 0]
		pinfo(3,1)		double = [1; 0; 0]
	end
	
	properties (Access = public, Dependent)
		mat
		n
	end

	properties (Access = public)
		descrip = ''
	end
	
	properties (Access = public, Dependent)
		private
	end
	
	properties (GetAccess = private, SetAccess = immutable)
		container		ni.spm12.internal.MapsContainer
		index
	end
	
	properties (Access = private, Transient)
		prMat
		map
	end

	methods (Static)
		function this = open (dataset, arg)
			arguments
				dataset(1,:)
				arg.numVolumes(1,:)			double {mustBeInteger, mustBePositive}
				arg.structure(1,:)			string {mustBeMember(arg.structure, ["volume","surface","lefthemi","righthemi"])}
				arg.splitHemispheres(1,1)	logical
			end

			if ischar(dataset) || isstring(dataset) || iscellstr(dataset)
				dataset = string(dataset);
			end
			if isfield(arg, 'numVolumes')
				assert(isequal(size(arg.numVolumes), size(dataset)), 'Matrix dimensions must agree.');
			else
				arg.numVolumes = zeros(size(dataset));
			end

			if isstring(dataset)
				fcn = @(f,n)ni.spm12.internal.DatasetContainer(@()ni.load.dataset(f), n);
				dataset = arrayfun(fcn, dataset, arg.numVolumes);
			elseif isa(dataset, 'ni.types.Dataset')
				fcn = @(f,n)ni.spm12.internal.DatasetContainer(@()getDataset(f), n);
				dataset = arrayfun(fcn, dataset, arg.numVolumes);
			elseif isa(dataset, 'function_handle')
				dataset = ni.spm12.internal.DatasetContainer(dataset, arg.numVolumes);
			elseif ~isa(dataset, 'ni.spm12.internal.DatasetContainer')
				error('First argument must be a file name or dataset.');
			end
			if isempty(dataset)
				this = ni.spm12.vol.empty;
				return;
			end
			
			if isfield(arg, 'structure')
				arg.structure = unique(arg.structure, 'stable');
				if isfield(arg, 'splitHemispheres')
					warning('Argument "splitHemispheres" will be ignored since you specified "structure".');
				end
			else
				if ~isfield(arg, 'splitHemispheres')
					arg.splitHemispheres = false;
				end
				arg.structure = structures(dataset(1), arg.splitHemispheres);
				for i=2:length(dataset)
					arg.structure = intersect(arg.structure, structures(dataset(i), arg.splitHemispheres), 'stable');
				end
			end
			if isempty(arg.structure)
				this = ni.spm12.vol.empty;
				return;
			end

			% Extract maps
			this = cell(size(dataset));
			for i=1:length(dataset)
				container = ni.spm12.internal.MapsContainer(dataset(i), arg.structure);
				this{i} = spm_vol(container);
				this{i} = reshape(this{i}, [], length(arg.structure));
			end
			this = cat(1, this{:});
		end
	end

	methods (Access = ?ni.spm12.internal.MapsContainer)
		function this = vol (container)
			if nargin
				n = container.numVolumes;
				this(n,1).container = container;
				[this.container] = deal(container);
				n = num2cell((1:n)');
				[this.index] = n{:};
			end
		end
	end

	methods
		function fname = get.fname (this)
			fname = this.container.datasetContainer.name;
		end

		function this = set.fname (this, ~)
		end

		function dim = get.dim (this)
			m = getMap(this);
			dim = m.dim;
		end

		function this = set.dim (this, ~)
		end

		function mat = get.mat (this)
			if isempty(this.prMat)
				m = getMap(this);
				if m.isSurface
					this.prMat = eye(4);
				else
					this.prMat = m.space.matrix;
				end
			end
			mat = this.prMat;
		end

		function this = set.mat (this, mat)
			this.prMat = mat;
		end

		function n = get.n (this)
			n = [this.index, 1];
		end

		function this = set.n (this, ~)
		end

		function priv = get.private (this)
			priv = struct;
			m = getMap(this);
			if m.isSurface
				priv.private.metadata = struct('name', 'SurfaceID', 'value', getSurface(this.container));
			end
			priv.cdata.fname = this.container.datasetContainer.name;
		end

		function this = set.private (this, ~)
		end

		function s = spm_mesh_detect (this)
			s = getMap(this(1));
			s = s.isSurface;
		end

		function [sts, str] = spm_check_orientations (this, ~)
			sts = true;
			str = '';
			if numel(this) <= 1
				return;
			end

			m = getMap(this);
			try
				dims = cat(1, m.dim);
				sts = ~any(any(diff(dims,1,1),1));
			catch
				sts = false;
			end
			if ~sts
				str = 'The images do not all have the same dimensions.';
				if ~nargout, error('The dimensions must be identical for this procedure.'); end
				return;
			end
			
			if ~m(1).isSurface
				space = [m.space];
				matx = reshape(cat(3, space.matrix), [16, numel(m)]);
				if any(any(abs(diff(matx,1,2))>1e-4))
					sts = false;
					str = strvcat(str,'The images do not all have same orientation and/or voxel sizes.'); %#ok<DSTRVCT>
					if ~nargout, error('The orientations etc must be identical for this procedure.'); end
				end
			end
		end

		function [Y, XYZmm] = spm_read_vols (this, ~)
			spm_check_orientations(this);
			Y = getData(this);
			if nargout > 1
				m		= getMap(this(1));
				dims	= [m.dim, 1];
				[R,C,P] = ndgrid(1:dims(1), 1:dims(2), 1:dims(3));
				RCP     = [R(:), C(:), P(:), ones(numel(R),1)]';
				XYZmm   = this(1).mat(1:3,:) * RCP;
			end
		end

		function Y = spm_data_read (this, varargin)
			spm_check_orientations(this);
			if isempty(varargin)
				Y = getData(this);
			elseif ischar(varargin{1}) && ~isequal(varargin{1},':')
				m = getMap(this(1));
				if ~m(1).isSurface && strcmpi(varargin{1}, 'slice')
					Y = getData(this);
					Y = Y(:,:,varargin{2},:);
				elseif strcmpi(varargin{1}, 'xyz')
					Y = getData(this, varargin{2}');
				else
					error('Unknown input option.');
				end
			else
				Y = getData(this, varargin{:});
			end
		end

		function Y = spm_get_data(this, XYZ, ~)
			Y = getData(this, XYZ');
		end
		
		function Y = spm_sample_vol(this, x, y, z, ~)
			Y = getData(this, [x(:), y(:), z(:)]);
			Y = reshape(Y, size(x));
		end

		function V = spm_vol (this)
			V = this;
		end

		function flag = isVolume (this)
			flag = strcmp([this.container.structure], "volume");
		end

		function flag = isSurface (this)
			flag = ~strcmp([this.container.structure], "volume");
		end

		function xyz = getLocation (this)
			arguments
				this(1,1)		ni.spm12.vol
			end

			m = getMap(this);
			xyz = getLocation(m);
		end

		function D = getDataset (this)
			arguments
				this(1,:)		ni.spm12.vol
			end

			D = getDataset(getMap(this));
		end
	end
	
	methods (Access = private)
		function m = getMap (this)
			m = getMap([this.container], [this.index]);	
		end

		function Y = getData (this, varargin)
			sc = cat(2, this.pinfo)';
			m = getMap(this);
			if nargin == 1				
				Y = double(getData(m));
				d = 1 - ndims(Y);
				Y = Y .* shiftdim(sc(:,1),d) + shiftdim(sc(:,2),d);
			else
				Y = double(getData(m, varargin{:})) .* sc(:,1) + sc(:,2);
			end
		end
	end
end