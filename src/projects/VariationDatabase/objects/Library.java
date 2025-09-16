package src.projects.VariationDatabase.objects;

/**
 * Information about the library objects
 * @author afejes
 * @version $Revision: 3280 $
 */
// ESCA-JAVA0100:
// ESCA-JAVA0136:
public class Library {

	
	/*CREATE TABLE library(
			 library_id SERIAL PRIMARY KEY,  
			 name text,							 the internal name of the library : MM0044 
			 reference text,					 the internal ref of the library : SJ0095  
			 read_length integer,				 the maximal read length for the library 
			 read_length_alt integer,			 other read sizes, if the library is mixed 
			 cancer boolean,					 Cancer/Normal     
			 file_location text,				 path to find primary data 
			 snp_file_location text,			 path to find snp calls 
			 contact text,						 information on the "owner" of the library 
			 protocol text,						 the type of protocol from which the snps were derived - eg genome, RNA-Seq 
			 sample_cell_type text);			 primary/cell line 
	*/
	
	
	private int library_id;
	private String name;
	private String reference; 
	private int read_length;
	private int read_length_alt; 
	private int platform_id;
	private boolean cancer;
	private String file_location;
	private String contact;
	private String protocol;
	private boolean cell_line; 
	private String keywords;
	
	
	/**
	 * Use this when you already have a library id, however this will try to
	 * assign it in the insert statement, which will probably fail.
	 * 
	 * @param library_id
	 * @param name
	 * @param reference
	 * @param read_length
	 * @param read_length_alt
	 * @param cancer
	 * @param file_location
	 * @param contact
	 * @param protocol
	 * @param cell_line
	 * @param keywords
	 */
	// ESCA-JAVA0138:
	public Library(
			int library_id,
			String name,
			String reference, 
			int read_length,
			int read_length_alt, 
			boolean cancer,
			String file_location,
			String contact,
			String protocol,
			boolean cell_line,
			String keywords) {

		this.set_Library_id(library_id);
		this.set_Name(name);
		this.set_reference(reference); 
		this.set_Read_length(read_length);
		this.set_Read_length_alt(read_length_alt);
		this.set_cancer(cancer);
		this.set_file_location(file_location);
		this.set_contact(contact);
		this.set_protocol(protocol);
		this.set_cell_line(cell_line);
		this.set_keywords(keywords);
		
	}

	/**
	 * Use this function when there is no assigned library name. Library id will
	 * be set to -1, which will insert and auto assign a library name
	 * 
	 * @param name
	 * @param reference
	 * @param read_length
	 * @param read_length_alt
	 * @param cancer
	 * @param file_location
	 * @param contact
	 * @param protocol
	 * @param cell_line
	 * @param platform_id
	 * @param keywords
	 */
	public Library(
			String name,
			String reference, 
			int read_length,
			int read_length_alt, 
			boolean cancer,
			String file_location,
			String contact,
			String protocol,
			boolean cell_line,
			int platform_id,
			String keywords) {

		this.set_Library_id(-1);
		this.set_Name(name);
		this.set_reference(reference); 
		this.set_Read_length(read_length);
		this.set_Read_length_alt(read_length_alt);
		this.set_cancer(cancer);
		this.set_file_location(file_location);
		this.set_contact(contact);
		this.set_protocol(protocol);
		this.set_cell_line(cell_line);
		this.set_platform_id(platform_id);
		this.set_keywords(keywords);
	}

	
	
	
	public void set_Library_id(int library_id) 				{	this.library_id 		= library_id;		}
	public void set_Name(String name) 						{	this.name 				= name;				}
	public void set_reference(String reference) 			{	this.reference 			= reference;		}
	public void set_Read_length(int read_length) 			{	this.read_length 		= read_length;		}
	public void set_Read_length_alt(int read_length_alt)	{	this.read_length_alt 	= read_length_alt;	}
	public void set_platform_id(int platform_id)			{	this.platform_id 		= platform_id;		}
	public void set_cancer(boolean cancer) 					{	this.cancer 			= cancer;			}
	public void set_file_location(String file_location)		{	this.file_location		= file_location;	}
	public void set_contact(String contact) 				{	this.contact 			= contact;			}
	public void set_protocol(String protocol) 				{	this.protocol 			= protocol;			}
	public void set_cell_line(boolean cell_line) 			{	this.cell_line	= cell_line;	}	
	public void set_keywords(String keywords) 				{	this.keywords	= keywords;	}
	
	
	public int 		get_Library_id() 			{	return library_id;			}
	public String	get_Name() 					{	return name;				}
	public String	get_Reference()				{	return reference;			}
	public int 		get_Read_length() 			{	return read_length;			}
	public int 		get_Read_length_alt() 		{	return read_length_alt; 	}
	public int 		get_Platform_ID()		 	{	return platform_id;		 	}
	public boolean	get_Cancer()				{	return cancer;				}
	public String	get_file_location()			{	return file_location;		}
	public String	get_contact() 				{	return contact;				}
	public String	get_protocol() 				{	return protocol;			}
	public boolean 	get_cell_line() 			{	return cell_line;	}
	public String 	get_keywords() 				{	return keywords;	}
	
	public String insert_string_new() {
		
		if (library_id == -1) {
		
			return "Insert into Library ( name, reference, read_length, " +
					"read_length_alt, cancer, file_location, " +
					"contact, protocol, cell_line, platform_id, keywords) VALUES ('" + 
				get_Name() + "', '" +
				get_Reference() + "', '" +
				get_Read_length() + "', '" +
				get_Read_length_alt() + "', '" +
				get_Cancer() + "', '" +
				get_file_location() + "', '" +
				get_contact() + "', '" +
				get_protocol() + "', '" +
				get_cell_line() + "', '" +
				get_Platform_ID() + "', '" +
				get_keywords()  + "')";
		} else {
			return "Insert into Library (library_id, name, reference, read_length, " +
					"read_length_alt, cancer, file_location, " +
					"contact, protocol, cell_line, platform_id, keywords) VALUES ('" + 
				get_Library_id() + "', '" +
				get_Name() + "', '" +
				get_Reference() + "', '" +
				get_Read_length() + "', '" +
				get_Read_length_alt() + "', '" +
				get_Cancer() + "', '" +
				get_file_location() + "', '" +
				get_contact() + "', '" +
				get_protocol() + "', '" +
				get_cell_line() + "', '" +
				get_Platform_ID() + "', '" +
				get_keywords()  + "')";
		}
	}
	
	
	public String update_library_string() {
		String query = "UPDATE library SET name = '" + this.get_Name() +
				"', reference = '" + this.get_Reference() +
				"', read_length = '" + this.get_Read_length() + 
				"', read_length_alt = '" + this.get_Read_length_alt() +
				"', cancer = '" + this.get_Cancer() + 
				"', file_location = '" + this.get_file_location() +
				"', contact = '" + this.get_contact() +
				"', protocol = '" + this.get_protocol() +
				"', cell_line= '" + this.get_cell_line() +
				"', platform_id = '" + this.get_Platform_ID() +
				"', keywords = '" + this.get_keywords() +
				"' WHERE library_id = '" + this.get_Library_id() + "'";
		return query;
	}	
}
