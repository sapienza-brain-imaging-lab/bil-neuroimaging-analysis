function data = averagePatterns (this, options)
	arguments
		this(1,1)			ni.mvpa.MvpaDataset
		options.byFold(1,1)	logical = false
	end

	if this.hasDataset
		data = value(this.dataset.data);
	else
		data = this.dataset;
	end
	if options.byFold
		try
			data = splitapply(@(x) mean(x, 1), data, (this.foldIndices-1) * this.numLabels + this.labelIndices);
		catch
			log.error('Cannot average patterns by fold: not all labels are present in every fold.')
		end
		data = permute(reshape(data, this.numLabels, this.numFolds, this.numElements), [1,3,2]);
	else
		data = splitapply(@(x) mean(x, 1), data, this.labelIndices);
	end
end