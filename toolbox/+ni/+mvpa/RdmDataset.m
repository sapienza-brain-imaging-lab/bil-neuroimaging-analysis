classdef RdmDataset < ni.dataset.Dataset
	properties (GetAccess = public, SetAccess = private)
		rdmSpec(1,1)		ni.mvpa.RdmSpec
	end

	methods
		function this = RdmDataset (dataset, spec)
			arguments
				dataset(1,1)	ni.types.Dataset
				spec			ni.mvpa.RdmSpec {mustBeScalarOrEmpty} = ni.mvpa.RdmSpec.empty
			end

			dataset = getDataset(dataset);
			this = this@ni.dataset.Dataset(dataset.rows, dataset.space, dataset.data);

			if isempty(spec)
				if ~isscalar(dataset.source)
					error("This dataset does not contain an RDM.");
				end
				meta = dataset.source.header.extension;
				meta = meta(string([meta.code]) == "CIFTI");
				if isempty(meta)
					error("This dataset does not contain an RDM.");
				end
				meta = meta.metadata;
				spec = ni.mvpa.RdmSpec;
				try
					spec.numObservations = meta.numObservations;
					spec.numLabels = meta.numLabels;
					spec.numFolds = meta.numFolds;
					spec.numPatterns = meta.numPatterns;
					spec.patternType = meta.patternType;
					spec.labels = split(join(string(meta.labels), " "));
					spec.distance = meta.distance;
					spec.removeMean = meta.removeMean;
				catch
					error("This dataset does not contain an RDM.");
				end
				this.rdmSpec = spec;
			else
				this.rdmSpec = spec;
				createFile(this);
			end

			assert(this.dim(1) == this.rdmSpec.numLabels * (this.rdmSpec.numLabels-1) / 2);
			assert(this.dim(2) == this.rdmSpec.numPatterns);
		end
	end

	methods (Access = protected)
		function onCreateFile (this, fileName)
			if strlength(fileName) > 0
				if ~endsWith(fileName, ".dtseries.nii")
					error("An RDM dataset must be saved to a file with a 'dtseries.nii' extension.");
				end
			else
				fileName = "dataset.dtseries.nii";
			end
			if isempty(this.source) || ~isa(this.source, 'ni.image.nifti.NiftiFile')
				this.source = ni.image.nifti.NiftiFile(fileName, this);
			else	% Preserve header (set same format as previous source)
				this.source = ni.image.nifti.NiftiFile(fileName, this, this.source.header);
			end

			meta = this.source.header.extension.metadata;
			meta.contents = "rdm";
			meta.numObservations = this.rdmSpec.numObservations;
			meta.numLabels = this.rdmSpec.numLabels;
			meta.numFolds = this.rdmSpec.numFolds;
			meta.numPatterns = this.rdmSpec.numPatterns;
			meta.patternType = this.rdmSpec.patternType;
			meta.labels = this.rdmSpec.labels;
			meta.distance = this.rdmSpec.distance;
			meta.removeMean = this.rdmSpec.removeMean;
			this.source.header.extension.metadata = meta;
		end
	end

	methods
		function [varargout] = rsa (this, model, arg)
			arguments
				this(1,1)	ni.mvpa.RdmDataset
				model
				arg.predictorNames(1,:)			string = string.empty
				arg.centerPredictors(1,1)		logical
				arg.intercept(1,1)				logical
			end

			if isa(model, 'ni.mvpa.RsaModel') && isscalar(model)
				if isfield(arg, 'centerPredictors')
					model.centerPredictors = arg.centerPredictors;
				end
				if isfield(arg, 'intercept')
					model.intercept = arg.intercept;
				end
			else
				options = namedargs2cell(rmfield(arg, 'predictorNames'));
				model = ni.mvpa.RsaModel(model, arg.predictorNames, options{:});
			end
			[varargout{1:max(1,nargout)}] = estimate(model, this);
		end
	end
end
