/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2026 EDF S.A.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
  Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/*----------------------------------------------------------------------------*/

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <type_traits>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

#include "bft/bft_error.h"

#include "base/cs_base.h"
#include "base/cs_mem.h"
#include "base/cs_tree.h"

/*----------------------------------------------------------------------------*/

/*============================================================================
 * Public function prototypes
 *============================================================================*/

int
main (int argc, char *argv[])
{
  CS_UNUSED(argc);
  CS_UNUSED(argv);

  /* Verify type alias backward compatibility */
  static_assert(std::is_same<cs_tree_node_t, cs::tree::node>::value,
                "cs_tree_node_t must alias cs::tree::node");

  cs::tree::node *n;

  /* Build a small tree using new operator */
  cs::tree::node *root = new cs::tree::node("code_saturne");
  root->set_value_str(CS_APP_VERSION);
  root->add_child("fields");
  root->add_child("properties");
  cs::tree::node *neqs = root->add_child("equations");

  /* Set the first equation */
  cs::tree::node *neq1 = neqs->add_child("eq1");
  n = neq1->add_child_str("space_scheme", "cdovb");
  n = neq1->add_child_bool("do_diffusion", true);
  n = neq1->add_child_str("diffusion_hodgep", "dga");
  cs::tree::node *m = neq1->add_child_str("iterative_solver", "cg");
  n = m->add_child_real("epsilon", 1e-12);
  n = m->add_child_int("n_max_iterations", 2500);
  n = m->add_child_str("precond", "amg");

  /* Set the second equation */
  cs::tree::node *neq2 = neqs->add_child("eq2");
  n = neq2->add_child_str("space_scheme", "cdofb");
  n = neq2->add_child_bool("do_diffusion", true);
  n = neq2->add_child_bool("do_time", true);

  /* Set the third equation */
  cs::tree::node *neq3 = neqs->add_child("eq3");
  n = neq3->add_child_str("space_scheme", "hho_p1");
  n = neq3->add_child_bool("do_reaction", true);
  n = neq3->add_child_bool("do_diffusion", true);
  CS_UNUSED(n);

  /* Dump the tree */
  root->dump(CS_LOG_DEFAULT, 0);

  /* Search for nodes */

  n = root->get_or_add_node("/equations");
  n->dump(CS_LOG_DEFAULT, 0);
  n = root->get_or_add_node("equations/eq1/iterative_solver/precond");
  n->dump(CS_LOG_DEFAULT, 0);

  cs::tree::node *n1 = root->get_node("equations/eq1");
  n = n1->get_or_add_node("iterative_solver/precond");
  n->dump(CS_LOG_DEFAULT, 0);
  cs_log_printf(CS_LOG_DEFAULT, "eq1 precond = %s\n",
                n->get_value_str());
  n1->dump(CS_LOG_DEFAULT, 0);

  /* Test add_node, add_sibling, get_node_with_tag, find_node_simple,
     and get_sub_node_count member functions */
  {
    cs::tree::node *neq4 = root->add_node("equations/eq4");
    assert(neq4 != nullptr);
    assert(strcmp(neq4->name, "eq4") == 0);
    assert(root->get_node("equations/eq4") == neq4);

    cs::tree::node *neq5 = neq4->add_sibling("eq5");
    assert(neq5 != nullptr);
    assert(strcmp(neq5->name, "eq5") == 0);
    assert(neq4->next == neq5);

    neq1->set_tag("type", "fluid");
    assert(root->get_node_with_tag("equations/eq1", "type", "fluid") == neq1);
    assert(root->get_node_with_tag("equations/eq1", "type", "solid")
           == nullptr);

    assert(root->find_node_simple("eq1") == neq1);
    const cs::tree::node *croot = root;
    assert(croot->find_node_simple("eq1") == neq1);

    assert(root->get_sub_node_count("space_scheme") == 3);
    assert(root->get_sub_count("space_scheme") == 3);
    assert(root->get_sub_node_count_simple("space_scheme") == 3);
    assert(root->get_sub_count_simple("space_scheme") == 3);
  }

  /* Test tag assignment and replacement */
  cs::tree::node *test_node = new cs::tree::node("test_op");
  test_node->set_tag("source", "initial_source");
  assert(strcmp(test_node->get_tag("source"), "initial_source") == 0);

  /* Overwrite the tag */
  test_node->set_tag("source", "new_source");
  assert(strcmp(test_node->get_tag("source"), "new_source") == 0);

  /* Verify only one child named "source" exists */
  int source_count = 0;
  for (cs::tree::node *c = test_node->children; c != nullptr; c = c->next) {
    if (strcmp(c->name, "source") == 0)
      source_count++;
  }
  assert(source_count == 1);
  delete test_node;

  /* Test node member functions: boolean, integer, real values */
  {
    cs::tree::node *vnode = new cs::tree::node("vals");

    vnode->set_value_bool(true);
    assert(*vnode->get_values_bool() == true);
    bool bvals[2] = {true, false};
    vnode->set_values_bool(2, bvals);
    assert(vnode->get_values_bool()[0] == true);
    assert(vnode->get_values_bool()[1] == false);

    vnode->set_value_int(123);
    assert(*vnode->get_values_int() == 123);
    int ivals[2] = {456, 789};
    vnode->set_values_int(2, ivals);
    assert(vnode->get_values_int()[0] == 456);
    assert(vnode->get_values_int()[1] == 789);

    vnode->set_value_real(1.25);
    assert(*vnode->get_values_real() == 1.25);
    cs_real_t rvals[2] = {2.5, 3.75};
    vnode->set_values_real(2, rvals);
    assert(vnode->get_values_real()[0] == 2.5);
    assert(vnode->get_values_real()[1] == 3.75);

    delete vnode;
  }

  /* Test child value accessors and sibling with tag */
  {
    cs::tree::node *parent = new cs::tree::node("parent");
    parent->add_child_str("str_c", "abc");
    parent->add_child_bool("bool_c", true);
    parent->add_child_int("int_c", 42);
    parent->add_child_real("real_c", 3.14);

    assert(strcmp(parent->get_child_value_str("str_c"), "abc") == 0);
    assert(*parent->get_child_values_bool("bool_c") == true);
    assert(*parent->get_child_values_int("int_c") == 42);
    assert(*parent->get_child_values_real("real_c") == 3.14);

    cs::tree::node *s1 = parent->add_child("entry");
    s1->set_tag("id", "one");
    cs::tree::node *s2 = parent->add_child("entry");
    s2->set_tag("id", "two");

    assert(s1->get_sibling_with_tag("id", "one") == s1);
    assert(s1->get_sibling_with_tag("id", "two") == s2);
    assert(s2->get_sibling_with_tag("id", "one") == s1);
    assert(s2->get_sibling_with_tag("id", "two") == s2);
    assert(s1->get_sibling_with_tag("id", "none") == nullptr);

    delete parent;
  }

  /* Test cs::tree:: namespace getters handling nullptr */
  {
    assert(cs::tree::get_child(nullptr, "child") == nullptr);
    assert(cs::tree::get_next_of_name(nullptr) == nullptr);
    assert(cs::tree::get_tag(nullptr, "tag") == nullptr);
    assert(cs::tree::get_value_str(nullptr) == nullptr);
    assert(cs::tree::get_values_bool(nullptr) == nullptr);
    assert(cs::tree::get_values_int(nullptr) == nullptr);
    assert(cs::tree::get_values_real(nullptr) == nullptr);
    assert(cs::tree::get_child_value_str(nullptr, "c") == nullptr);
    assert(cs::tree::get_child_values_bool(nullptr, "c") == nullptr);
    assert(cs::tree::get_child_values_int(nullptr, "c") == nullptr);
    assert(cs::tree::get_child_values_real(nullptr, "c") == nullptr);
    assert(cs::tree::get_sibling_with_tag(nullptr, "t", "v") == nullptr);
    assert(cs::tree::add_node(nullptr, "a") == nullptr);
    assert(cs::tree::get_node(nullptr, "a") == nullptr);
    assert(cs::tree::get_node_count(nullptr, "a") == 0);
    assert(cs::tree::get_node_with_tag(nullptr, "a", "t", "v") == nullptr);
    assert(cs::tree::get_or_add_node(nullptr, "a") == nullptr);
    assert(cs::tree::add_child_str(nullptr, "a", "b") == nullptr);
    assert(cs::tree::add_child_bool(nullptr, "a", true) == nullptr);
    assert(cs::tree::add_child_int(nullptr, "a", 1) == nullptr);
    assert(cs::tree::add_child_real(nullptr, "a", 1.0) == nullptr);
    assert(cs::tree::find_node(nullptr, "a") == nullptr);
    assert(cs::tree::find_node_simple(nullptr, "a") == nullptr);
    assert(cs::tree::get_sub_node_count(nullptr, "a") == 0);
    assert(cs::tree::get_sub_node_count_simple(nullptr, "a") == 0);
    cs::tree::dump(CS_LOG_DEFAULT, 0, nullptr);
  }

  /* Free all the tree structure */
  delete root;
  root = nullptr;

  exit(EXIT_SUCCESS);
}
