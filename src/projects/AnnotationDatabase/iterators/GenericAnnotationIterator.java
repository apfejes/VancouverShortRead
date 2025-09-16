package src.projects.AnnotationDatabase.iterators;


import java.util.NoSuchElementException;
import java.util.Vector;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * Annotation Iterator wrapper
 * @author alirezak
 * @version 1.0
 * 
 */
public class GenericAnnotationIterator implements Iterable<AnnotationRecord> {
	private static boolean display_version = true;
	private AnnotationIterator it;
	private Vector <AnnotationRecord> buffer;
	private Log_Buffer LB = null;

	public GenericAnnotationIterator(Log_Buffer logbuffer, String format,
			String file) {
		LB = logbuffer;
		buffer = new Vector <AnnotationRecord> ();
		if (display_version) {
			LB.Version("Generic Annotation Iterator", "$Revision: 2937 $");
			display_version = false;
		}
		if (it == null) {
			if (format.equalsIgnoreCase("ecr-promoter")) { //ECR promoters
				it = new ECRPromoterIterator(LB, file);
			} else if (format.equalsIgnoreCase("ecr-tfbs")) { //ECR transcription binding factors.
				it = new ECRTFBindingSites(LB, file);
			} else if (format.equalsIgnoreCase("ucr")) { //Ultar conserved regions
				it = new UCRIterator(LB, file);
			} else if (format.equalsIgnoreCase("miRNA")) { //Micro RNAs
				it = new MiRNAIterator(LB, file);
			} else if (format.equalsIgnoreCase("cancer-gene")) {	//Consensus cancer geness
				it = new CancerGenesAIterator(LB, file);
			} else if (format.equalsIgnoreCase("omim-gene")) { //OMIM genes
				it = new OMIMGenesIterator(LB, file);
			} else if (format.equalsIgnoreCase("multi7ways")) { //Conserved regions.
				it = new Multi7WayIterator(LB, file);
			} else if (format.equalsIgnoreCase("cosmic")) { //known somatic variations in cancer.
				it = new COSMICIterator(LB, file);
			} else if (format.equalsIgnoreCase("known-gene")) { //known somatic variations in cancer.
				it = new KnownGenesIterator(LB, file);
			} else if (format.equalsIgnoreCase("ucsc-exons")) { //known somatic variations in cancer.
				it = new UCSCExonsIterator(LB, file);
			} else if (format.equalsIgnoreCase("oreganno")) { //known somatic variations in cancer.
				it = new OregannoIterator(LB, file);
			} else if (format.equalsIgnoreCase("ucsc-utr")) { //known somatic variations in cancer.
				it = new UcscUTRIterator(LB, file);
			} else if (format.equalsIgnoreCase("ucsc-first-intron")) { //ucsc known first introns.
				it = new UCSCFirstIntronsIterator(LB, file);
			} else if (format.equalsIgnoreCase("ucsc-promoter")) { //known somatic variations in cancer.
				it = new UCSCPromotersIterator(LB, file);
			} else if (format.equalsIgnoreCase("miRNA-target")) { //miRNA targets.
				it = new MiRNATargetIterator(LB, file);
			} else if (format.equalsIgnoreCase("reg-poten")) { //Regulatory Potential Targets.
				it = new RegulatoryPotentialIterator(LB, file);
			}else if (format.equalsIgnoreCase("ens-gene-hg19")) { //Regulatory Potential Targets.
				it = new EnsGenesIterator_hg19(LB, file);
			} else if (format.equalsIgnoreCase("known-exon")) { //Exons from the UCSC's known genes track. 
				it = new KnownExonsIterator(LB, file);
			} else if (format.equalsIgnoreCase("known-intron")) { //Introns from the UCSC's known genes track. 
				it = new KnownIntronsIterator(LB, file);
			} else if (format.equalsIgnoreCase("phast-cons")) {  
				it = new PhastConsElements(LB, file);
			} else if (format.equalsIgnoreCase("gwas-cat")) {  
				it = new GwasCatalogIterator(LB, file);
			} else if (format.equalsIgnoreCase("target-scan")) {  
				it = new TargetScanIterator(LB, file);
			} else if (format.equalsIgnoreCase("wg-rna")) {  
				it = new WgRnaIterator(LB, file);
			} else if (format.equalsIgnoreCase("tfbs-cons")) {  
				it = new TfbsConsSitesIterator(LB, file);
			} else if (format.equalsIgnoreCase("tfbs-encode")) {  
				it = new EncodeTfbsIterator(LB, file);
			} else if (format.equalsIgnoreCase("tfbs-encode-hg18")) {  
				it = new EncodeTfbsIterator_hg18(LB, file);
			} else if (format.equalsIgnoreCase("known-3utr")) { 
				it = new Known3PUTRIterator(LB, file);
			} else if (format.equalsIgnoreCase("known-5utr")) { 
				it = new Known5PUTRIterator(LB, file);
			} else if (format.equalsIgnoreCase("known-promoter")) { 
				it = new KnownPromoterIterator(LB, file);
			} else if (format.equalsIgnoreCase("vista-enhancer")) { 
				it = new VistaEnhancersIterator(LB, file);
			} else if (format.equalsIgnoreCase("cancer-gene-census")) { 
				it = new CancerGeneCensusIterator(LB, file);
			} else if (format.equalsIgnoreCase("msk-cancer-gene")) { 
				it = new MskCancerGeneIterator(LB, file);
			} else if (format.equalsIgnoreCase("encode-chip-seq")) { 
				it = new EncodeChipSeqPeak_hg18(LB, file);
			} else if (format.equalsIgnoreCase("shm")) { 
				it = new SHM_TargetIterator(LB, file);
			} else {
				LB.error("Did not recognize Indel_caller type: " + format);
				LB.die();
			}
		}
	}

	public GenericAnnotationIterator(Log_Buffer logbuffer, AnnotationIterator iter) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("Generic Annotation Iterator", "$Revision: 2937 $");
			display_version = false;
		}
		it = iter;
	}

	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}
		AnnotationRecord to_return = null;
		try {
			to_return = it.next();
		} catch (NoSuchElementException nsee) {
			return null;
		}
		return to_return;
	}


	public boolean hasNext() {
		if (buffer.size() != 0) {
			return true;
		}else{
			try{
				AnnotationRecord r = it.next();
				if (r == null) {
					return false;
				} else {
					buffer.add(r);
					return true;
				}
			}catch (NoSuchElementException nsee){
				return false;
			}
		}
	}


	public AnnotationIterator iterator() {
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
