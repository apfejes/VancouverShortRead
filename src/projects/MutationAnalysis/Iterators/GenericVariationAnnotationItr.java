package src.projects.MutationAnalysis.Iterators;

import java.util.Iterator;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.MutationAnalysis.objects.VariationAnnotationRecord;

public class GenericVariationAnnotationItr implements VariationAnnotationItrInterface{

	private String file;
	private String format;
	private static Log_Buffer LB;
	private VariationAnnotationItrInterface itr;
	public GenericVariationAnnotationItr(Log_Buffer LB, String file, String format){
		this.file = file;
		this.format = format;
		GenericVariationAnnotationItr.LB = LB;
	}

	@SuppressWarnings("unchecked")
	public Iterator<VariationAnnotationRecord> iterator() {
		if (format.equals("snp-basic")){
			itr = new BasicVariationAnnotationRecordItr(LB, file);
		} else if (format.equals("snp-germline")){
			itr = new GermlineVariationAnnotationRecordItr(LB, file);
		} else if (format.equals("somatic")){
			itr = new SomaticVariationAnnotationRecordItr(LB, file);
		} else if (format.equals("rare")){
			itr = new RareVariationAnnotationRecordItr(LB, file);
		}else {
			LB.error("invalid format for variation file " + format);
			LB.die();
		}
		return (Iterator<VariationAnnotationRecord>) itr;
	}
	
	public void close(){
		itr.close();
	}

	@Override
	public String getHeader() {
		return itr.getHeader();
	}

	@Override
	public boolean hasNext() {
		// TODO Auto-generated method stub
		return itr.hasNext();
	}

	@Override
	public VariationAnnotationRecord next() {
		// TODO Auto-generated method stub
		return itr.next();
	}
}
