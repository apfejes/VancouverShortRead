package src.projects.MutationAnalysis.Iterators;

import src.projects.VariationDatabase.objects.VariationRecord;

public interface VariationItrInterface extends Iterable<VariationRecord> {
	public String getHeader();
	public void close();
	boolean hasNext();
	VariationRecord next();
}
