package src.projects.Transcript_DB.libs;

import java.util.Iterator;

import src.projects.Transcript_DB.objects.Junction;

/**
 * Iterator over Junction objects for retrieving/handling junctions 
 * @author afejes
 * @version $Revision: 2730 $
 */

public interface JunctionIterator extends Iterator<Junction>
{
	/**
	 * Close the file reader and other specific stuff.
	 * @param verbose
	 */
	void close(boolean verbose);
	
}
