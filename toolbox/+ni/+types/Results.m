classdef (Abstract, HandleCompatible) Results < matlab.mixin.Heterogeneous
	properties (GetAccess = public, SetAccess = {?ni.types.Results, ?io.serializer})
		directory(1,1)		string
		fileName(1,1)		string
	end

	methods (Access = public, Sealed)
		function this = getResults (this)
			if isempty(this)
				this = ni.results.Results.empty;
				return;
			end
			for i=1:numel(this)
				this(i) = onGetResults(this(i));
			end
		end

		function this = getReference (this)
			if isempty(this)
				this = ni.reference.results.Results.empty;
				return;
			end
			for i=1:numel(this)
				this(i) = onGetReference(this(i));
			end
		end

		function flush (this)
			for i=1:numel(this)
				onFlush(this(i));
			end
		end

		function C = collection (this)
			C = ni.reference.Collection.empty;
			for i=1:numel(this)
				this(i) = onGetResults(this(i));
				C(i) = ni.reference.Collection(this(i).fileName);
				add(C(i), this(i).structure);
				add(C(i), arrayfun(@(x)x.stats, this(i).contrast), 'overlay', true);	
			end
		end

		function S = collectionSet (this)
			S = ni.reference.CollectionSet(collection(this));
		end

		function B = show (this, parent, arg)
			arguments
				this(1,1)			ni.results.Results
				parent				matlab.ui.container.Container {mustBeScalarOrEmpty} = matlab.ui.container.Container.empty
				arg.Contrast(1,1)	string
				arg.Basins(1,1)		logical
				arg.Mode(1,1)		string {mustBeMember(arg.Mode, ["auto","slice","surface"])} = "auto"
			end

			this = getResults(this);
			C = collection(this);
			B = show(C, parent, 'Mode', arg.Mode);
			if isfield(arg, 'Contrast')
				j = [this.contrast.name] == arg.Contrast;
				if any(j)
					if isfield(arg, 'Basins') && arg.Basins
						D = this.contrast(j).stats.clusterization.basinMapDataset;
						D.renderOptions.alpha = 0.2;
						B.Overlay = [C.overlay(j), getReference(D)];
					else
						B.Overlay = C.overlay(j);
					end
				end
			end
		end

		function B = browse (this, varargin)
			ni.internal.require("ni.ui.BrowserWindow", "BIL Neuroimaging UI Toolbox");
			B = ni.ui.BrowserWindow('Results', this, varargin{:});
		end
	end

	methods (Access = protected)
		function this = onGetResults (this)
		end

		function this = onGetReference (this)
		end

		function onFlush (~)
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (classInfo)
	classInfo.AfterDecoding = @afterDecoding;
end

function this = afterDecoding (this, decoder)
	this.directory = io.abspath(this.directory, decoder.Options.ReferenceFolder);
end