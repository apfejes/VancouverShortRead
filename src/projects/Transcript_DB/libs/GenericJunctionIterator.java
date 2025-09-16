package src.projects.Transcript_DB.libs;

import java.util.NoSuchElementException;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Transcript_DB.objects.Junction;


/**
 * Junction Iterator wrapper
 * @author VSRAP
 * @version $Revision: 2937 $
 * 
 */
public class GenericJunctionIterator implements Iterable<Junction> {
	private static boolean display_version = true;
	private JunctionIterator it;
	private Junction next;
	private Log_Buffer LB = null;

	public GenericJunctionIterator(Log_Buffer logbuffer, String format,
			String file) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("Generic Junction Iterator", "$Revision: 2937 $");
			display_version = false;
		}
		if (it == null) {
			if (format.equalsIgnoreCase("simple")) {
				it = new SimpleJunctionIterator(LB, file);
			} else {
				LB.error("Did not recognize Indel_caller type: " + format);
				LB.error("Please check that you have not made a spelling mistake when providing the snp caller type");
				LB.die();
			}
		}
	}

	public GenericJunctionIterator(Log_Buffer logbuffer, JunctionIterator iter) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("Generic Junction Iterator", "$Revision: 2937 $");
			display_version = false;
		}
		it = iter;
	}

	public Junction next() {
		Junction to_return = next;
		try {
			if (to_return == null) {
				next = it.next();
				to_return = next;
			} else {
				next = null;
			}
		} catch (NoSuchElementException nsee) {
			return null;
		}
		return to_return;
	}


	public JunctionIterator iterator() {
		return this.it;
	}

	/**
	 * Close whichever Iterator was being used.
	 */
	public void close() {

		if (it != null) {
			it.close(false);
			it = null;
		} else {
			LB.warning("Cannot close: Iterator doesn't exist");
		}
	}

}
