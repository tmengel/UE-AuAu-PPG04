#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent6()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-819010.2,225.6143,4641064);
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
   
   Double_t g_avg_et2_cent6_fx1127[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent6_fy1127[8] = { 911.1063, 9919.394, 144950, 736060.2, 2031519, 3970964, 6183702, 3640121 };
   Double_t g_avg_et2_cent6_fex1127[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent6_fey1127[8] = { 1.063584, 13.11667, 202.0112, 1053.044, 2954.003, 5856.531, 9207.345, 5476.376 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent6_fx1127,g_avg_et2_cent6_fy1127,g_avg_et2_cent6_fex1127,g_avg_et2_cent6_fey1127);
   gre->SetName("g_avg_et2_cent6");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent61127 = new TH1F("Graph_g_avg_et2_cent61127","Graph",100,0,185.8);
   Graph_g_avg_et2_cent61127->SetMinimum(1);
   Graph_g_avg_et2_cent61127->SetMaximum(4368061);
   Graph_g_avg_et2_cent61127->SetDirectory(nullptr);
   Graph_g_avg_et2_cent61127->SetStats(0);
   Graph_g_avg_et2_cent61127->SetLineWidth(2);
   Graph_g_avg_et2_cent61127->SetMarkerStyle(20);
   Graph_g_avg_et2_cent61127->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent61127->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent61127->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent61127->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent61127->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent61127->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent61127->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent61127->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent61127->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent61127->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent61127->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent61127->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent61127->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent61127->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent61127->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent61127->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent61127->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent61127->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent61127->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent61127->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent61127);
   
   gre->Draw("apl");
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
      tex = new TLatex(0.19,0.75,"12-14%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
