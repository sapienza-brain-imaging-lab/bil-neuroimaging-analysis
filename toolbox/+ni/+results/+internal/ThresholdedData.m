classdef ThresholdedData < data.view.DataView
	properties (Access = private)
		dataset
	end
	
	methods (Access = protected)
		function this = initialize (this, dataset)
			arguments
				this						ni.results.internal.ThresholdedData
				dataset(1,1)				ni.results.StatisticalMap
			end
			
			assert(dataset.data == this.dataSource, 'You must pass the dataset as the second argument and its data as the first.');
			this.dataset		= dataset;
			this.readOnly		= true;
		end
		
		function data = getData (this, subs)
			data = getData(this.dataSource, subs);
			data(~this.dataset.mask(subs{:})) = NaN;
		end
	end
end
