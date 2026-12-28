      subroutine printer3(na,nb,nc) 

      write(11,'(''g [H('')',advance='no') 
      call subprint(11,na) 
      write(11,'('','')',advance='no') 
      call subprint(11,nb) 
      write(11,'('','')',advance='no') 
      call subprint(11,nc) 
      write(11,'('',y)] = H('')',advance='no') 
      call subprint(11,na) 
      write(11,'('','')',advance='no') 
      call subprint(11,nb) 
      write(11,'('','')',advance='no') 
      call subprint(11,nc) 
      write(11,'('',y) ; '')') 

      write(12,'(''id H('')',advance='no') 
      call subprint(12,na) 
      write(12,'('','')',advance='no') 
      call subprint(12,nb) 
      write(12,'('','')',advance='no') 
      call subprint(12,nc) 
      write(12,'('',y) = H[('')',advance='no') 
      call subprint(12,na) 
      write(12,'('','')',advance='no') 
      call subprint(12,nb) 
      write(12,'('',y)] ; '')') 

      return 
      end 
*** 
