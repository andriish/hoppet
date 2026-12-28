      subroutine subprint(n,na) 
      if ( na.lt.0 ) then 
        write (n,102,advance='no') na 
      else 
        write (n,101,advance='no') na 
      endif 
      return 
  101 format(i1) 
  102 format(i2) 
      end 


