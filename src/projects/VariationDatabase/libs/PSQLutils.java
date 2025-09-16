package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;

import org.postgresql.copy.CopyManager;

import src.lib.Error_handling.PSQLInterfaceException;
import src.lib.ioInterfaces.Log_Buffer;


/**
 * A core PSQL resource for processing common Variation Database Queries
 * @author afejes
 * @version $Revision: 3670 $
 */
// ESCA-JAVA0136:
public class PSQLutils {

	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLInterface db;
	
	public PSQLutils(Log_Buffer logbuffer, String const_file, String database) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("PSQLutils", "$Revision: 3670 $");
			display_version = false;
		}
		db = new PSQLInterface(LB, const_file, database);	
	}

	public void close() {
		db.destroy();
	}
	
	public void setAutoCommit (boolean flag) {
		db.setAutoCommit(flag);
	}
	
	/**
	 * Replace this with PSQLroutines version, when possible.
	 * @param library_name
	 * @return
	 */
	public int get_library_id(String library_name) {
		
		String query = "SELECT library_id FROM library WHERE name = '" + library_name + "'";
		int id  =  0;
		ResultSet r1 = select_statement(query);
		boolean found = PSQLroutines.do_next(r1);
		if (!found) {
			LB.error("Could not find library : " + library_name);
			LB.error("Please check that the library exists in the database.");
			LB.die();
		}
		id = PSQLutils.get_field_Integer(r1, "library_id");
		if (PSQLutils.do_next(r1)) {
			LB.error("too many rows with the same library name.");
			LB.die();
		}
		PSQLutils.close_resultset(r1);
		return id;		
	}
	
	
	
	/**
	 * Use this function to get the count for any "select count(....) " based query.
	 * @param query
	 * @return
	 */
	public int get_count(String query) {
		ResultSet rs1 = select_statement(query);
		PSQLutils.do_next(rs1);
		int count = PSQLutils.get_field_Integer(rs1, 1);
		PSQLutils.close_resultset(rs1);
		return count;
	}
	

	/**
	 * This command is for non-select queries: eg, create table, drop table,
	 * alter table, insert, etc. Use select_statement() for select queries.
	 * 
	 * @param query
	 * @return
	 */
	public int run_SQL(String query) {
		int rs = -1;
		try {
			rs = db.run_query(query);
		} catch (PSQLInterfaceException psqlie) {
			LB.error(psqlie.getMessage());
			LB.error("Initialization failed for PSQL Interface.  Quit Now.");
			LB.die();
		}
		return rs;
		
	}

	public ResultSet select_statement_large_query(String query) {
		ResultSet rs = null;
		try {
			rs = db.run_select_large_query(query);
		} catch (PSQLInterfaceException psqlie) {
			LB.error(psqlie.getMessage());
			LB.error("Initialization failed for PSQL Interface.  Quit Now.");
			LB.die();
		}
		return rs;
		
	}

	public ResultSet select_statement(String query) {
		ResultSet rs = null;
		try {
			rs = db.run_select(query);
		} catch (PSQLInterfaceException psqlie) {
			LB.error(psqlie.getMessage());
			LB.error("Initialization failed for PSQL Interface.  Quit Now.");
			LB.die();
		}
		return rs;
		
	}
	
	public static String get_field_String(ResultSet rs, String field_name) {
		String f = null;
		try {
			f = rs.getString(field_name);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving field by name: " + field_name);
		}	
		return f;
	}
	
	public static String get_field_String(ResultSet rs, int field_number) {
		String f = null;
		try {
			f = rs.getString(field_number);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving field by number:" + field_number);
		}	
		return f;
	}
	
	public static int get_field_Integer(ResultSet rs, String field_name) {
		int f = 0;
		try {
			f = rs.getInt(field_name);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_name);
		}
		return f;
	}
	
	
	public static int get_field_Integer(ResultSet rs, int field_number) {
		int f = 0;
		try {
			f = rs.getInt(field_number);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_number);
		}
		return f;
	}

	public static long get_field_Long(ResultSet rs, String field_name) {
		long f = 0;
		try {
			f = rs.getLong(field_name);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_name);
		}
		return f;
	}
	
	
	public static long get_field_Long(ResultSet rs, int field_number) {
		long f = 0;
		try {
			f = rs.getLong(field_number);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_number);
		}
		return f;
	}

	public static double get_field_Double(ResultSet rs, String field_name) {
		double f = 0;
		try {
			f = rs.getDouble(field_name);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_name);
		}
		return f;
	}
	
	public static double get_field_Double(ResultSet rs, int field_number) {
		double f = 0;
		try {
			f = rs.getDouble(field_number);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_number);
		}
		return f;
	}
	
	public static boolean get_field_Boolean(ResultSet rs, String field_name) {
		boolean f = false;
		try {
			f = rs.getBoolean(field_name);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_name);
		}
		return f;
	}
	
	public static boolean get_field_Boolean(ResultSet rs, int field_number) {
		boolean f = false;
		try {
			f = rs.getBoolean(field_number);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while retrieving/inserting " + field_number);
		}
		return f;
	}
	
	
	public static void close_resultset(ResultSet rs) {
		try {
			rs.close();
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to close Resultset.");
		}
	}

	public static void close_preparedstatement(PreparedStatement ps) {
		try {
			ps.close();
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to close PreparedStatement.");
		}
	}

	public static boolean do_next(ResultSet rs) {
		boolean f = false;
		try {
			f = rs.next();
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured moving to next in ResultSet.");
		}
		return f;
	}

	/**
	 * Run a vacuum on the database. To run on a specific table, set param to
	 * the table name, otherwise, set to "".
	 * @param param
	 */
	public void vacuum_db(String param) {
		db.run_vacuum_private(param);
	}
	
	//******************* pass through prepared statements **************//
	
	public PreparedStatement ps_create(String s) {
		PreparedStatement ps = null;
		try {
			ps = db.create_PS(s);
		} catch (PSQLInterfaceException psqlie) {
			LB.error(psqlie.getMessage());
			LB.error("Initialization failed for PSQL Interface.  Quit Now.");
			LB.die();
		}
		return ps;
	}
	
	/**
	 *  Get resultset - Use for Select Queries 
	 * @param ps
	 * @return
	 */
	public static ResultSet ps_get_resultset(PreparedStatement ps) {
		try {
			return ps.executeQuery();
		} catch (SQLException sqle){
			PSQLutils.handle_exception(sqle, "error executing prepared statement - get resultset");
		}
		return null;
	}
	
	
	/**
	 * Execute Update  - use for insert, update and delete queries.
	 * @param ps
	 * @return
	 */
	public static int ps_executeUpdate(PreparedStatement ps) {
		try {
			return ps.executeUpdate();
		} catch (SQLException sqle){
			PSQLutils.handle_exception(sqle, "executing PreparedStatement (Update)");
		}
		return 0;
	}
	
	
	
	public static void ps_set_param (PreparedStatement ps, int index, int value) {
		try {
			ps.setInt(index, value);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to set value for prepared statement. (Index = " + index + ", value = " 
					+ value + ")");
		} 
	}
	
	public static void ps_set_param (PreparedStatement ps, int index, double value) {
		try {
			ps.setDouble(index, value);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to set value for prepared statement. (Index = " + index + ", value = " 
					+ value + ")");
		} 
	}
	
	public static void ps_set_param (PreparedStatement ps, int index, char value) {
		try {
			ps.setString(index, String.valueOf(value));
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to set value for prepared statement. (Index = " + index + ", value = " 
					+ value + ")");
		} 
	}
	
	public static void ps_set_param (PreparedStatement ps, int index, String value) {
		try {
			ps.setString(index, value);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to set value for prepared statement. (Index = " + index + ", value = " 
					+ value + ")");			
		}
	}
	
	public static void ps_set_param (PreparedStatement ps, int index, Boolean value) {
		try {
			ps.setBoolean(index, value);
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to set value for prepared statement. (Index = " + index + ", value = " 
					+ value + ")");			
		}
	}
	
	public static void ps_close(PreparedStatement ps) {
		try {
			ps.close();
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to close Prepared Statement.");
		}
	}
	
	/**
	 * Use this function to get the count for any "select count(....) " based prepared statement - Parameters must be set first.
	 * @param ps
	 * @return
	 */
	public static int ps_get_count(PreparedStatement ps) {	
		ResultSet rs1 = ps_get_resultset(ps);
		PSQLutils.do_next(rs1);
		int count = PSQLutils.get_field_Integer(rs1, 1);
		PSQLutils.close_resultset(rs1);
		return count;
	}
	
	public static void ps_addBatch(PreparedStatement ps) {
		try {
			ps.addBatch();
		} catch (SQLException sqle) {
			handle_exception(sqle, "Occured while trying to add prepared statement to batch for delayed processing");
		}
	}
	
	public static int[] ps_executeBatch(PreparedStatement ps) {
		int[] rows = null;
		try {
			rows = ps.executeBatch();
		} catch (SQLException sqle) {
			sqle.getNextException();

			
			Exception e = null;
			while ((e = sqle.getNextException()) != null) {
				LB.error(e.getMessage());
			}
			handle_exception(sqle, "Occured while trying to excute batch processing for prepared statement");
		}
		return rows;
	
	}
	
	
	
	//**************** handle exceptions centrally ***********************//
	
	public static void handle_exception(SQLException se, String x) {
		se.printStackTrace();
		LB.error(x);
		LB.error("SQLException: " + se.getMessage());
		LB.error("SQLState: " + se.getSQLState());
		LB.error("VendorError: " + se.getErrorCode());
		LB.die();
	}

	/**
	 * returns the copy api handler used to insert rows using the copy statement.
	 * @return
	 */
	public CopyManager getCopyAPI() {
		return db.getCopyAPI();
	}
	
	
}
