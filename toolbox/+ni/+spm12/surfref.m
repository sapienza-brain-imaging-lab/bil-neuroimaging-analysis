classdef surfref < handle
	%   NI.SPM12.SURFREF     Helper class for NI.SPM12.VOL
	
	properties (GetAccess = public, SetAccess = private)
		vertices
		faces
		geometricType
		brainStructure
		numNodes
		fileName
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		surface
		hemisphere
	end

	properties (Access = private, Transient)
		prSurface		ni.space.surface.Mesh
	end

	methods (Access = public, Static)
		function [this, surfRef] = load (xVol)
			if ~isfield(xVol, 'G')
				this = ni.spm12.surfref.empty;
				surfRef = ni.reference.surface.Surface.empty;
			elseif isa(xVol.G, 'ni.spm12.surfref')
				this = xVol.G;
				M = this.surface;
				createFile(M);
				surfRef = ni.reference.surface.Surface(M);
			elseif isstruct(xVol.G)
				M = ni.space.surface.Mesh(xVol.G.vertices, xVol.G.faces);
				if isfield(xVol.G, 'geometricType')
					M.geometricType = xVol.G.geometricType;
				end
				if isfield(xVol.G, 'brainStructure')
					M.brainStructure = xVol.G.brainStructure;
				else
					M.brainStructure = ni.types.BrainStructure.CortexLeft;
				end
				this = ni.spm12.surfref(M);
				M = this.surface;
				createFile(M);
				surfRef = ni.reference.surface.Surface(M);
			elseif ischar(xVol.G)
				surfRef = ni.reference.Surface(xVol.G);
				M = surfRef.surface;
				this = ni.spm12.surfref(M);
				surfRef = ni.reference.surface.Surface(M);
			else
				error('Invalid surface specification.');
			end
		end
	end

	methods
		function this = surfref (mesh)
			arguments
				mesh(1,:)	ni.space.surface.Mesh
			end

			this.prSurface = mesh;
			M = join(mesh);
			this.vertices = M.node;
			this.faces = M.triangle;
			this.geometricType = mesh(1).geometricType;
			this.brainStructure = [mesh.brainStructure];
			this.numNodes = [mesh.numNodes];
			if ~isempty(M.source) && ~isempty(M.source.file)
				this.fileName = char(M.source.file.absoluteName);
			else
				this.fileName = 'surface.gii';
			end
		end
	end
	
	methods
		function f = spm_file (this, varargin) %#ok<VANUS> 
			f = this.fileName;
		end
		
		function f = isstruct (~)
			f = true;
		end
		
		function f = char (this)
			f = this.fileName;
		end

		function S = structures (this, mask)
			arguments
				this(1,1)		ni.spm12.surfref
				mask(1,:)		logical
			end

			S = ni.types.structures.NodeSet.empty;
			M = this.surface;
			n = [0, cumsum(this.numNodes)];
			for i=1:length(M)
				msk = mask(n(i)+1:n(i+1));
				S(i) = ni.types.structures.NodeSet(sum(msk));
				S(i).brainStructure = this.brainStructure(i);
				S(i).nodeList = find(msk);
				S(i).surfaceSet.surface = M(i);
			end
		end

		function M = get.surface (this)
			if isempty(this.prSurface)
				n = [0, cumsum(this.numNodes)];
				face = this.faces;
				for i=1:length(this.numNodes)
					k = all(face <= n(i+1), 2);
					f = face(k,:);
					face(k,:) = [];
					face = face - n(i+1);
					this.prSurface(i) = ni.space.surface.Mesh(this.vertices(n(i)+1:n(i+1),:), f);
					this.prSurface(i).brainStructure = this.brainStructure(i);
					this.prSurface(i).geometricType = this.geometricType;
				end
			end
			M = this.prSurface;
		end

		function h = get.hemisphere (this)
			if this.brainStructure.hemisphere == ni.types.Hemisphere.Left
				h = 'LH';
			else
				h = 'RH';
			end
		end
	end
end