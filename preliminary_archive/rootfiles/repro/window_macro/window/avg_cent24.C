#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent24()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-5.002626,227.8704,28.34821);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent24_fx1065[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent24_fy1065[8] = { 0.1258139, 0.4964718, 1.477784, 3.66943, 6.814198, 10.91828, 16.0136, 20.52359 };
   Double_t g_avg_et_cent24_fex1065[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent24_fey1065[8] = { 0.0001818322, 0.0007242059, 0.002174153, 0.005461886, 0.0102814, 0.01667091, 0.02456546, 0.03170456 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent24_fx1065,g_avg_et_cent24_fy1065,g_avg_et_cent24_fex1065,g_avg_et_cent24_fey1065);
   gre->SetName("g_avg_et_cent24");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent241065 = new TH1F("Graph_g_avg_et_cent241065","Graph",100,0,185.8);
   Graph_g_avg_et_cent241065->SetMinimum(0);
   Graph_g_avg_et_cent241065->SetMaximum(26.68067);
   Graph_g_avg_et_cent241065->SetDirectory(nullptr);
   Graph_g_avg_et_cent241065->SetStats(0);
   Graph_g_avg_et_cent241065->SetLineWidth(2);
   Graph_g_avg_et_cent241065->SetMarkerStyle(20);
   Graph_g_avg_et_cent241065->SetMarkerSize(1.2);
   Graph_g_avg_et_cent241065->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent241065->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent241065->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent241065->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent241065->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent241065->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent241065->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent241065->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent241065->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent241065->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent241065->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent241065->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent241065->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent241065->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent241065->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent241065->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent241065->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent241065->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent241065->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent241065->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent241065);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"48-50%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
