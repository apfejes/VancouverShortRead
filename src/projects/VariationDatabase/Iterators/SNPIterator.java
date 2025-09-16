package src.projects.VariationDatabase.Iterators;

import java.util.Iterator;

import src.lib.objects.SNP;

/**
 * AligneReadsIterator is an Iterator that also contain a File reader.
 * It can read alignedreads from different alignment formats.
 * @author tcezard
 * @version $Revision: 2928 $
 *
 */
public interface SNPIterator extends Iterator<SNP>
{
	/**
	 * Close the file reader and other specific stuff.
	 * @param verbose
	 */
	void close(boolean verbose);
	
}
