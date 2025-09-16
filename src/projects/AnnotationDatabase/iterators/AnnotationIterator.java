package src.projects.AnnotationDatabase.iterators;


import java.util.Iterator;

import src.projects.AnnotationDatabase.objects.AnnotationRecord;



/**
 * Iterator over AnnotationRecord objects for retrieving/handling junctions 
 * @author alirezak
 * @version: 1.00 $
 */

public interface AnnotationIterator extends Iterator<AnnotationRecord>
{
	/**
	 * Close the file reader and other specific stuff.
	 * @param verbose
	 */
	void close(boolean verbose);
	
}
