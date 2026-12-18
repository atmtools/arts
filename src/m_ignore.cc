/*!
  \file   m_ignore.cc
  \author Stefan Buehler <sbuehler@ltu.se>
  \date   Fri Jun 14 17:09:05 2002
  
  \brief  Implementation of Ignore.
  
  This file contains the implementation of the supergeneric method
  Ignore.
*/

#include <workspace.h>

#include <chrono>
#include <thread>

/* Workspace method: Doxygen documentation will be auto-generated */
void Ignore(const Wsv) { ARTS_TIME_REPORT }

/* Workspace method: Doxygen documentation will be auto-generated */
void Touch(Wsv) { ARTS_TIME_REPORT }

/* Workspace method: Doxygen documentation will be auto-generated */
void Sleep(const Numeric& seconds) {
  ARTS_TIME_REPORT

  std::this_thread::sleep_for(std::chrono::duration<Numeric>(seconds));
}
