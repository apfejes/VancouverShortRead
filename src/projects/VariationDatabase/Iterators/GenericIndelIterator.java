package src.projects.VariationDatabase.Iterators;

import java.util.NoSuchElementException;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.projects.VariationDatabase.LocationIterators.UCSCBSNPIndelLocationIterator;
import src.projects.VariationDatabase.LocationIterators.VCFDBSNPIndelLocationIterator;


/**
 * This method provides a general wapper around various indel call file formats
 * @author VSRAP
 * @version $Revision: 3491 $
 */
public class GenericIndelIterator implements Iterable<Indel>{
	private static boolean display_version = true;
	private IndelIterator it;
	private Indel next;
	private final Log_Buffer LB;
	
	
	// ESCA-JAVA0138:
	/**
	 * Create a generic Iterator used to read the Aligned reads and return it.
	 * If aligner is already initialized, it will not re-initialize unless it is
	 * closed first.
	 * 
	 * @param logbuffer
	 * @param format
	 * @param file
	 */
	public GenericIndelIterator(Log_Buffer logbuffer, String format, String file) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("Generic_Indel_Iterator", "$Revision: 3491 $");
			display_version = false;	
		}
		if (it == null) { 
			if (format.equalsIgnoreCase("gff")) {
				it = new GffIndelIterator(LB, file);
			} else if (format.equalsIgnoreCase("wtsspipeline")) {
				it = new WtssPipeLineIndelIterator(LB, file);
			} else if (format.equalsIgnoreCase("cgi")) {
				it = new CGIIndelIterator(LB, file);
			} else if (format.equalsIgnoreCase("vcf_short")) {
				it = new VCFShortIndelIterator(LB, file);
			} else if (format.equalsIgnoreCase("vcf")) {
				it = new VCFIndelIterator(LB, file);
			} else if (format.equalsIgnoreCase("dbsnp_vcf")) {
				it = new VCFDBSNPIndelLocationIterator(LB, file);
			} else if (format.equalsIgnoreCase("dbsnp_ucsc")) {
				it = new UCSCBSNPIndelLocationIterator(LB, file);
			} else if (format.equalsIgnoreCase("sam")) {
				it = new SAMIndelIterator(LB, file);
			} else {
				LB.error("Did not recognize Indel_caller type: " + format);
				LB.error("Please check that you have not made a spelling mistake when providing the snp caller type");
				LB.die();
			}
		}
	}
	
	public GenericIndelIterator(Log_Buffer logbuffer, IndelIterator iter) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("Generic Indel Iterator", "$Revision: 3491 $");
			display_version = false;
		}
		it = iter;
	}

	
	public Indel next() {
		Indel to_return=next;
		try {
			if (to_return==null) {
				next=it.next();
				to_return=next;
			}
			next = null;
		} catch (NoSuchElementException nsee) {
			return null;
		}
		return to_return;
	}
	
	public boolean hasNext() {
		if (next!=null){
			return true;
		}else{
			try{
				next=it.next();
			}catch (NoSuchElementException nsee){
				next=null;
			}
			if (next!=null){
				return true;
			}else{
				return false;
			}
		}
	}

	public IndelIterator iterator() {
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
